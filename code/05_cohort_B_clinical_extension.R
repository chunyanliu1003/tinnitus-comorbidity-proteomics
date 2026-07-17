# Cohort B clinical phenotypic extension analysis

source(file.path(
  Sys.getenv("TINNITUS_PROJECT_ROOT", unset = "."),
  "code", "00_setup_and_helpers.R"
))

clinical <- as.data.table(
  readxl::read_excel(FILE$clinical_extension, sheet = 1)
)

required_columns <- c(
  "id", "age_at_enrollment", "sex",
  "migraine", "history_headache",
  "allergic_rhinitis_history", "sinusitis_history",
  "hypertension", "coronary_heart_disease",
  "dyslipidemia", "diabetes",
  "cerebrovascular_disease", "thyroid_dysfunction",
  "cervical_spondylosis", "autoimmune_diseases",
  "tinnitus_frequency",
  "cranial_tinnitus", "tinnitus_hyperacusis",
  "tinnitus_hearing_difficulty", "tinnitus_aural_fullness",
  "tinnitus_vertigo"
)

assert_columns(clinical, required_columns, "clinical")

clinical[
  is.na(migraine) & history_headache == 0,
  migraine := 0
]

clinical[, mixed_tone_tinnitus := fcase(
  tinnitus_frequency == 2, 1L,
  tinnitus_frequency %in% c(0, 1), 0L,
  default = NA_integer_
)]

disease_variables <- c(
  "migraine",
  "allergic_rhinitis_history",
  "sinusitis_history",
  "hypertension",
  "coronary_heart_disease",
  "dyslipidemia",
  "diabetes",
  "cerebrovascular_disease",
  "thyroid_dysfunction",
  "cervical_spondylosis",
  "autoimmune_diseases"
)

feature_variables <- c(
  "cranial_tinnitus",
  "mixed_tone_tinnitus",
  "tinnitus_hyperacusis",
  "tinnitus_hearing_difficulty",
  "tinnitus_aural_fullness",
  "tinnitus_vertigo"
)

fit_clinical_association <- function(data, disease, feature) {
  variables <- c(
    disease, feature,
    "age_at_enrollment", "sex"
  )

  model_data <- data[
    complete.cases(data[, ..variables]),
    ..variables
  ]

  result <- data.table(
    Disease = disease,
    Feature = feature,
    N = nrow(model_data),
    N_disease = sum(model_data[[disease]] == 1L),
    N_feature = sum(model_data[[feature]] == 1L)
  )

  if (nrow(model_data) < 20L ||
      length(unique(model_data[[disease]])) < 2L ||
      length(unique(model_data[[feature]])) < 2L ||
      min(table(model_data[[disease]])) < 10L ||
      min(table(model_data[[feature]])) < 10L) {
    return(cbind(
      result,
      data.table(
        OR = NA_real_,
        CI_low = NA_real_,
        CI_high = NA_real_,
        P_value = NA_real_,
        Status = "Insufficient data or variation"
      )
    ))
  }

  model_data[[disease]] <- as.numeric(model_data[[disease]])
  model_data[[feature]] <- as.integer(model_data[[feature]])
  model_data[, sex := factor(sex)]

  fit <- tryCatch(
    glm(
      reformulate(
        c(disease, "age_at_enrollment", "sex"),
        response = feature
      ),
      family = binomial(),
      data = model_data
    ),
    error = function(e) NULL
  )

  estimate <- extract_glm_term(fit, disease)

  cbind(
    result,
    estimate[, .(OR, CI_low, CI_high, P_value)],
    data.table(Status = ifelse(
      is.na(estimate$P_value),
      "Model failed",
      "OK"
    ))
  )
}

association_grid <- CJ(
  Disease = disease_variables,
  Feature = feature_variables,
  unique = TRUE
)

clinical_results <- parallel_scan(
  seq_len(nrow(association_grid)),
  function(index) {
    fit_clinical_association(
      data = clinical,
      disease = association_grid$Disease[index],
      feature = association_grid$Feature[index]
    )
  }
)

clinical_results[
  ,
  FDR_within_feature := p.adjust(P_value, method = "BH"),
  by = Feature
]

clinical_results[
  ,
  FDR_global := p.adjust(P_value, method = "BH")
]

setorder(clinical_results, Feature, P_value)
write_result(
  clinical_results,
  "clinical_disease_tinnitus_feature_associations.csv"
)

clinical[, multimorbidity_count := count_binary_complete(
  clinical,
  disease_variables
)]

cardiometabolic_variables <- c(
  "hypertension",
  "dyslipidemia",
  "coronary_heart_disease",
  "diabetes"
)

clinical[, cardiometabolic_count := count_binary_complete(
  clinical,
  cardiometabolic_variables
)]

clinical[, frailty_group := fcase(
  multimorbidity_count >= 3L, 1L,
  multimorbidity_count == 0L, 0L,
  default = NA_integer_
)]

clinical[, cardiometabolic_group := fcase(
  cardiometabolic_count >= 2L, 1L,
  cardiometabolic_count == 0L, 0L,
  default = NA_integer_
)]

fit_group_feature <- function(data, group_variable, feature) {
  fit_clinical_association(
    data = data,
    disease = group_variable,
    feature = feature
  )
}

group_results <- rbindlist(list(
  rbindlist(lapply(feature_variables, function(feature) {
    result <- fit_group_feature(
      clinical,
      "cardiometabolic_group",
      feature
    )
    result[, Clinical_group := "Cardiometabolic"]
    result
  }), fill = TRUE),
  rbindlist(lapply(feature_variables, function(feature) {
    result <- fit_group_feature(
      clinical,
      "frailty_group",
      feature
    )
    result[, Clinical_group := "Frailty-predominant"]
    result
  }), fill = TRUE)
), fill = TRUE)

group_results[
  ,
  FDR_within_group := p.adjust(P_value, method = "BH"),
  by = Clinical_group
]

write_result(
  group_results,
  "clinical_subtype_feature_associations.csv"
)

clinical_phi <- cor(
  as.matrix(clinical[, ..disease_variables]),
  use = "pairwise.complete.obs",
  method = "pearson"
)

fwrite(
  as.data.table(clinical_phi, keep.rownames = "Disease"),
  file.path(DIR$results, "clinical_disease_phi_correlation.csv")
)

cat(
  "Clinical extension analysis completed.\n",
  "Participants: ", nrow(clinical), "\n",
  sep = ""
)
