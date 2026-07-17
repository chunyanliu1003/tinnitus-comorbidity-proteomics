# Proteome-wide association, disease-protein association, and mediation analysis

source(file.path(
  Sys.getenv("TINNITUS_PROJECT_ROOT", unset = "."),
  "code", "00_setup_and_helpers.R"
))

analysis <- readRDS(file.path(
  DIR$derived,
  "cohort_A_analysis_dataset.rds"
))

retained_diseases <- fread(file.path(
  DIR$results,
  "cwas_retained_diseases.csv"
))

proteomics <- fread(FILE$proteomics)
assert_unique_id(proteomics, "eid", "proteomics")

protein_variables <- setdiff(names(proteomics), "eid")
missing_fraction <- vapply(
  proteomics[, ..protein_variables],
  function(x) mean(is.na(x)),
  numeric(1)
)

protein_variables <- protein_variables[missing_fraction <= 0.20]

if (length(protein_variables) != 2911L) {
  warning(
    "The quality-controlled proteomic dataset contains ",
    length(protein_variables),
    " proteins; the manuscript reports 2,911."
  )
}

proteomics <- proteomics[, c("eid", protein_variables), with = FALSE]
protein_data <- merge(analysis, proteomics, by = "eid", all = FALSE)
protein_data <- prepare_covariates(protein_data)

saveRDS(
  protein_data,
  file.path(DIR$derived, "cohort_A_proteomic_analysis_dataset.rds")
)

protein_scan <- parallel_scan(
  protein_variables,
  function(protein) {
    fit_continuous_exposure(
      data = protein_data,
      outcome = "tinnitus",
      exposure = protein,
      covariates = COVARIATES,
      standardize_exposure = FALSE
    )
  }
)

setnames(protein_scan, "Variable", "Protein")
protein_scan[, FDR := p.adjust(P_value, method = "BH")]
setorder(protein_scan, P_value)

write_result(protein_scan, "tinnitus_protein_associations.csv")

key_proteins <- protein_scan[
  FDR < 0.05,
  .(Protein, OR, CI_low, CI_high, P_value, FDR)
]

write_result(key_proteins, "tinnitus_key_proteins.csv")

disease_variables <- retained_diseases$Variable
key_protein_variables <- key_proteins$Protein

association_grid <- CJ(
  Disease = disease_variables,
  Protein = key_protein_variables,
  unique = TRUE
)

disease_protein_results <- parallel_scan(
  seq_len(nrow(association_grid)),
  function(index) {
    disease <- association_grid$Disease[index]
    protein <- association_grid$Protein[index]

    fit_linear_exposure(
      data = protein_data,
      outcome = protein,
      exposure = disease,
      covariates = COVARIATES
    )
  }
)

disease_protein_results[, `:=`(
  Disease = association_grid$Disease,
  Protein = association_grid$Protein
)]

disease_protein_results[, FDR_global := p.adjust(P_value, method = "BH")]
disease_protein_results[
  ,
  FDR_within_disease := p.adjust(P_value, method = "BH"),
  by = Disease
]

setorder(disease_protein_results, P_value)
write_result(
  disease_protein_results,
  "disease_key_protein_associations.csv"
)

prepare_sem_data <- function(data, disease, protein) {
  required <- unique(c(
    disease, protein, "tinnitus", COVARIATES
  ))

  model_data <- data[complete.cases(data[, ..required]), ..required]

  if (nrow(model_data) < 100L ||
      min(table(model_data[[disease]])) < 10L ||
      min(table(model_data$tinnitus)) < 10L) {
    return(NULL)
  }

  protein_sd <- sd(model_data[[protein]], na.rm = TRUE)
  if (!is.finite(protein_sd) || protein_sd == 0) {
    return(NULL)
  }

  covariate_matrix <- model.matrix(
    ~ age + sex + education + townsend + residence + ethnicity,
    data = model_data
  )

  covariate_matrix <- covariate_matrix[
    ,
    colnames(covariate_matrix) != "(Intercept)",
    drop = FALSE
  ]

  colnames(covariate_matrix) <- make.names(
    colnames(covariate_matrix),
    unique = TRUE
  )

  sem_data <- data.frame(
    disease_var = as.numeric(model_data[[disease]]),
    protein_var = as.numeric(scale(model_data[[protein]])),
    outcome_var = ordered(as.integer(model_data$tinnitus)),
    covariate_matrix,
    check.names = FALSE
  )

  sem_data
}

extract_lavaan_label <- function(parameter_table, label) {
  row <- parameter_table[parameter_table$label == label, ]

  if (nrow(row) == 0L) {
    return(c(
      estimate = NA_real_,
      se = NA_real_,
      p_value = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_
    ))
  }

  c(
    estimate = row$est[1],
    se = row$se[1],
    p_value = row$pvalue[1],
    ci_low = row$ci.lower[1],
    ci_high = row$ci.upper[1]
  )
}

run_one_mediation <- function(data, disease, protein) {
  sem_data <- prepare_sem_data(data, disease, protein)

  if (is.null(sem_data)) {
    return(data.table(
      Disease = disease,
      Protein = protein,
      N = 0L,
      Converged = FALSE,
      Status = "Insufficient data or variation"
    ))
  }

  covariate_terms <- setdiff(
    names(sem_data),
    c("disease_var", "protein_var", "outcome_var")
  )
  covariate_text <- paste(covariate_terms, collapse = " + ")

  model_text <- paste0(
    "protein_var ~ a*disease_var + ", covariate_text, "\n",
    "outcome_var ~ b*protein_var + cprime*disease_var + ", covariate_text, "\n",
    "indirect := a*b\n",
    "direct := cprime\n",
    "total := direct + indirect\n",
    "proportion_mediated := indirect/total"
  )

  fit <- tryCatch(
    lavaan::sem(
      model = model_text,
      data = sem_data,
      ordered = "outcome_var",
      estimator = "WLSMV"
    ),
    error = function(e) NULL
  )

  if (is.null(fit) || !isTRUE(lavaan::lavInspect(fit, "converged"))) {
    return(data.table(
      Disease = disease,
      Protein = protein,
      N = nrow(sem_data),
      Converged = FALSE,
      Status = "Model did not converge"
    ))
  }

  parameter_table <- lavaan::parameterEstimates(
    fit,
    ci = TRUE,
    level = 0.95
  )

  a <- extract_lavaan_label(parameter_table, "a")
  b <- extract_lavaan_label(parameter_table, "b")
  direct <- extract_lavaan_label(parameter_table, "cprime")
  indirect <- extract_lavaan_label(parameter_table, "indirect")
  total <- extract_lavaan_label(parameter_table, "total")
  proportion <- extract_lavaan_label(
    parameter_table,
    "proportion_mediated"
  )

  data.table(
    Disease = disease,
    Protein = protein,
    N = nrow(sem_data),
    Converged = TRUE,
    Status = "OK",
    a_estimate = a["estimate"],
    a_se = a["se"],
    a_p = a["p_value"],
    b_estimate = b["estimate"],
    b_se = b["se"],
    b_p = b["p_value"],
    direct_estimate = direct["estimate"],
    direct_se = direct["se"],
    direct_p = direct["p_value"],
    indirect_estimate = indirect["estimate"],
    indirect_se = indirect["se"],
    indirect_p = indirect["p_value"],
    indirect_ci_low = indirect["ci_low"],
    indirect_ci_high = indirect["ci_high"],
    total_estimate = total["estimate"],
    total_p = total["p_value"],
    proportion_mediated = proportion["estimate"],
    proportion_mediated_p = proportion["p_value"]
  )
}

mediation_grid <- CJ(
  Disease = disease_variables,
  Protein = key_protein_variables,
  unique = TRUE
)

mediation_results <- vector("list", nrow(mediation_grid))

progressr::with_progress({
  progress <- progressr::progressor(
    along = seq_len(nrow(mediation_grid))
  )

  for (index in seq_len(nrow(mediation_grid))) {
    mediation_results[[index]] <- run_one_mediation(
      data = protein_data,
      disease = mediation_grid$Disease[index],
      protein = mediation_grid$Protein[index]
    )
    progress()
  }
})

mediation_results <- rbindlist(mediation_results, fill = TRUE)

mediation_results[
  Converged == TRUE,
  indirect_FDR_global := p.adjust(indirect_p, method = "BH")
]

mediation_results[
  Converged == TRUE,
  indirect_FDR_within_disease := p.adjust(indirect_p, method = "BH"),
  by = Disease
]

mediation_results[
  Converged == TRUE,
  direct_FDR_global := p.adjust(direct_p, method = "BH")
]

mediation_results[
  Converged == TRUE,
  total_FDR_global := p.adjust(total_p, method = "BH")
]

setorder(mediation_results, indirect_p)
write_result(mediation_results, "disease_protein_tinnitus_mediation.csv")

write_result(
  mediation_results[
    Converged == TRUE &
      indirect_FDR_global < 0.05
  ],
  "disease_protein_tinnitus_mediation_significant.csv"
)

cat(
  "Proteomic analysis completed.\n",
  "Proteins tested: ", nrow(protein_scan), "\n",
  "Key proteins: ", nrow(key_proteins), "\n",
  "Mediation models: ", nrow(mediation_results), "\n",
  sep = ""
)
