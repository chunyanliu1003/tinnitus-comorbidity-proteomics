# Tinnitus subtype proteomics and longitudinal outcome analysis

source(file.path(
  Sys.getenv("TINNITUS_PROJECT_ROOT", unset = "."),
  "code", "00_setup_and_helpers.R"
))

protein_data <- readRDS(file.path(
  DIR$derived,
  "cohort_A_proteomic_analysis_dataset.rds"
))

assignments <- fread(file.path(
  DIR$results,
  "all_comorbidity_stratum_assignments.csv"
))

subtype_data <- merge(
  protein_data,
  assignments[, .(eid, subtype)],
  by = "eid",
  all = FALSE
)

non_protein_columns <- unique(c(
  names(readRDS(file.path(
    DIR$derived,
    "cohort_A_analysis_dataset.rds"
  ))),
  "subtype"
))

protein_variables <- setdiff(
  names(subtype_data),
  non_protein_columns
)

protein_means <- vapply(
  subtype_data[, ..protein_variables],
  mean,
  numeric(1),
  na.rm = TRUE
)

protein_sds <- vapply(
  subtype_data[, ..protein_variables],
  sd,
  numeric(1),
  na.rm = TRUE
)

valid_proteins <- protein_variables[
  is.finite(protein_sds) & protein_sds > 0
]

for (protein in valid_proteins) {
  subtype_data[, (protein) := (
    get(protein) - protein_means[[protein]]
  ) / protein_sds[[protein]]]
}

subtypes <- c(
  "Isolated",
  "Cardiometabolic",
  "Frailty-predominant"
)

subtype_results <- rbindlist(lapply(subtypes, function(subtype_name) {
  stratum_data <- subtype_data[
    subtype == subtype_name &
      tinnitus %in% c(0L, 1L)
  ]

  results <- parallel_scan(
    valid_proteins,
    function(protein) {
      fit_continuous_exposure(
        data = stratum_data,
        outcome = "tinnitus",
        exposure = protein,
        covariates = COVARIATES,
        standardize_exposure = FALSE
      )
    }
  )

  setnames(results, "Variable", "Protein")
  results[, Subtype := subtype_name]
  results[, FDR := p.adjust(P_value, method = "BH")]
  results
}), fill = TRUE)

setorder(subtype_results, Subtype, P_value)
write_result(
  subtype_results,
  "subtype_specific_protein_associations.csv"
)

threshold_summary <- subtype_results[
  ,
  .(
    P_less_5e_3 = sum(P_value < 5e-3, na.rm = TRUE),
    P_less_5e_4 = sum(P_value < 5e-4, na.rm = TRUE),
    P_less_5e_5 = sum(P_value < 5e-5, na.rm = TRUE),
    FDR_less_0_05 = sum(FDR < 0.05, na.rm = TRUE)
  ),
  by = Subtype
]

write_result(
  threshold_summary,
  "subtype_protein_threshold_summary.csv"
)

followup <- fread(FILE$followup)
assert_unique_id(followup, "eid", "followup")
assert_columns(
  followup,
  c("eid", "currently_suffering_tinnitus"),
  "followup"
)

followup[
  !currently_suffering_tinnitus %in% c(0, 1),
  currently_suffering_tinnitus := NA_integer_
]

followup_data <- merge(
  subtype_data[tinnitus == 1L],
  followup[
    !is.na(currently_suffering_tinnitus),
    .(
      eid,
      persistent_tinnitus = as.integer(
        currently_suffering_tinnitus
      )
    )
  ],
  by = "eid",
  all = FALSE
)

prognostic_results <- rbindlist(lapply(subtypes, function(subtype_name) {
  stratum_data <- followup_data[subtype == subtype_name]

  results <- parallel_scan(
    valid_proteins,
    function(protein) {
      fit_continuous_exposure(
        data = stratum_data,
        outcome = "persistent_tinnitus",
        exposure = protein,
        covariates = COVARIATES,
        standardize_exposure = FALSE,
        minimum_n = 30L
      )
    }
  )

  setnames(results, "Variable", "Protein")
  results[, Subtype := subtype_name]
  results[, FDR := p.adjust(P_value, method = "BH")]
  results
}), fill = TRUE)

setorder(prognostic_results, Subtype, P_value)

write_result(
  prognostic_results,
  "subtype_longitudinal_protein_associations.csv"
)

write_result(
  prognostic_results[P_value < 0.05],
  "subtype_longitudinal_nominal_associations.csv"
)

cat(
  "Subtype proteomic analysis completed.\n",
  "Participants with follow-up outcome: ", nrow(followup_data), "\n",
  sep = ""
)
