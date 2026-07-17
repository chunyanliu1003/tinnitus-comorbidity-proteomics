# Cohort A phenotype construction and comorbidity-wide association study

source(file.path(
  Sys.getenv("TINNITUS_PROJECT_ROOT", unset = "."),
  "code", "00_setup_and_helpers.R"
))

baseline <- fread(FILE$baseline)
disease_dates <- fread(FILE$disease_dates)
covariates <- fread(FILE$covariates)
dictionary <- fread(FILE$disease_dictionary)

assert_unique_id(baseline, "eid", "baseline")
assert_unique_id(disease_dates, "eid", "disease_dates")
assert_unique_id(covariates, "eid", "covariates")

assert_columns(
  baseline,
  c("eid", "assessment_date", "tinnitus_response"),
  "baseline"
)
assert_columns(covariates, c("eid", COVARIATES), "covariates")
assert_columns(
  dictionary,
  c("variable", "icd3", "disease_name", "include_both_sexes"),
  "dictionary"
)

if (!"date_variable" %in% names(dictionary)) {
  dictionary[, date_variable := {
    field_number <- suppressWarnings(as.integer(sub("^p", "", variable)))
    ifelse(
      is.na(field_number),
      NA_character_,
      paste0("p", field_number - 1L)
    )
  }]
}

dictionary[, include_both_sexes := include_both_sexes %in%
             c(TRUE, 1, "1", "yes", "Yes", "TRUE")]

analysis <- merge(baseline, disease_dates, by = "eid", all = FALSE)
analysis <- merge(analysis, covariates, by = "eid", all = FALSE)

analysis[, assessment_date := as.IDate(assessment_date)]

valid_map <- dictionary[
  include_both_sexes == TRUE &
    variable %in% names(analysis) &
    date_variable %in% names(analysis)
]

if (nrow(valid_map) == 0L) {
  stop("No valid disease date-variable pairs were found.")
}

for (index in seq_len(nrow(valid_map))) {
  disease_variable <- valid_map$variable[index]
  date_variable <- valid_map$date_variable[index]

  diagnosis_date <- as.IDate(analysis[[date_variable]])

  analysis[, (disease_variable) := as.integer(
    !is.na(diagnosis_date) &
      !is.na(assessment_date) &
      diagnosis_date <= assessment_date
  )]
}

response <- tolower(trimws(as.character(analysis$tinnitus_response)))

is_most <- startsWith(response, "yes, now most or all")
is_lot <- startsWith(response, "yes, now a lot")
is_some <- startsWith(response, "yes, now some")
is_history <- startsWith(response, "yes, but not now")
is_never <- startsWith(response, "no, never")
is_invalid <- grepl("do not know|prefer not", response)

analysis[, tinnitus := fifelse(
  is_most | is_lot | is_some,
  1L,
  fifelse(is_never, 0L, NA_integer_)
)]

analysis[, tinnitus_frequency := fcase(
  is_most, "Most or all of the time",
  is_lot, "A lot of the time",
  is_some, "Some of the time",
  default = NA_character_
)]

analysis[
  is_history | is_invalid | is.na(tinnitus_response),
  `:=`(tinnitus = NA_integer_, tinnitus_frequency = NA_character_)
]

analysis <- analysis[!is.na(tinnitus)]
analysis <- prepare_covariates(analysis)

disease_variables <- valid_map$variable
disease_variables <- disease_variables[disease_variables %in% names(analysis)]

if (length(disease_variables) != 927L) {
  warning(
    "The analysis contains ", length(disease_variables),
    " eligible disease variables; the manuscript reports 927."
  )
}

analysis_output_columns <- unique(c(
  "eid", "assessment_date", "tinnitus", "tinnitus_frequency",
  COVARIATES, disease_variables
))

analysis_dataset <- analysis[, ..analysis_output_columns]
saveRDS(
  analysis_dataset,
  file.path(DIR$derived, "cohort_A_analysis_dataset.rds")
)

run_cwas <- function(data, disease_list, covariate_list, stratum_name) {
  scan_results <- parallel_scan(
    disease_list,
    function(disease) {
      result <- fit_binary_exposure(
        data = data,
        outcome = "tinnitus",
        exposure = disease,
        covariates = covariate_list
      )
      result[, Stratum := stratum_name]
      result
    }
  )

  scan_results[, FDR := p.adjust(P_value, method = "BH")]
  scan_results[order(P_value)]
}

cwas_all <- run_cwas(
  analysis_dataset,
  disease_variables,
  COVARIATES,
  "All participants"
)

cwas_all <- merge(
  cwas_all,
  valid_map[, .(Variable = variable, icd3, disease_name)],
  by = "Variable",
  all.x = TRUE
)

cwas_all[, Retained_for_downstream := (
  FDR < 0.05 &
    N_exposed >= 1000L
)]

write_result(cwas_all, "cwas_all_diseases.csv")

retained_diseases <- cwas_all[
  Retained_for_downstream == TRUE,
  .(Variable, icd3, disease_name, N_exposed, OR, CI_low, CI_high, P_value, FDR)
]

write_result(retained_diseases, "cwas_retained_diseases.csv")

sex_levels <- levels(analysis_dataset$sex)
sex_results <- lapply(sex_levels, function(level_value) {
  subgroup <- analysis_dataset[sex == level_value]
  subgroup_covariates <- setdiff(COVARIATES, "sex")

  result <- run_cwas(
    subgroup,
    disease_variables,
    subgroup_covariates,
    paste0("Sex_", level_value)
  )

  merge(
    result,
    valid_map[, .(Variable = variable, icd3, disease_name)],
    by = "Variable",
    all.x = TRUE
  )
})

sex_results <- rbindlist(sex_results, fill = TRUE)
write_result(sex_results, "cwas_sex_stratified.csv")

phi_correlation <- cor(
  as.matrix(
    analysis_dataset[
      tinnitus == 1L,
      ..retained_diseases$Variable
    ]
  ),
  use = "pairwise.complete.obs",
  method = "pearson"
)

fwrite(
  as.data.table(phi_correlation, keep.rownames = "Variable"),
  file.path(DIR$results, "retained_disease_phi_correlation.csv")
)

cat(
  "Cohort A analysis completed.\n",
  "Participants: ", nrow(analysis_dataset), "\n",
  "Diseases tested: ", nrow(cwas_all), "\n",
  "Diseases retained: ", nrow(retained_diseases), "\n",
  sep = ""
)
