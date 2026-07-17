# Setup and shared helper functions
required_packages <- c(
  "data.table", "readxl", "writexl",
  "future", "furrr", "progressr", "lavaan"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the following packages before running the analysis: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(future)
  library(furrr)
  library(progressr)
})

PROJECT_ROOT <- normalizePath(
  Sys.getenv("TINNITUS_PROJECT_ROOT", unset = "."),
  mustWork = FALSE
)

DIR <- list(
  code = file.path(PROJECT_ROOT, "code"),
  raw = file.path(PROJECT_ROOT, "data_raw"),
  metadata = file.path(PROJECT_ROOT, "metadata"),
  derived = file.path(PROJECT_ROOT, "data_derived"),
  results = file.path(PROJECT_ROOT, "results"),
  figures = file.path(PROJECT_ROOT, "figures")
)

invisible(lapply(DIR[c("derived", "results", "figures")], dir.create,
                 recursive = TRUE, showWarnings = FALSE))

FILE <- list(
  baseline = file.path(DIR$raw, "cohort_A_baseline.csv"),
  disease_dates = file.path(DIR$raw, "cohort_A_disease_dates.csv"),
  covariates = file.path(DIR$raw, "cohort_A_covariates.csv"),
  disease_dictionary = file.path(DIR$metadata, "disease_dictionary.csv"),
  proteomics = file.path(DIR$raw, "cohort_A_proteomics.csv"),
  followup = file.path(DIR$raw, "cohort_A_followup.csv"),
  clinical_extension = file.path(DIR$raw, "cohort_B_clinical.xlsx"),
  psychosocial = file.path(DIR$raw, "cohort_A_psychosocial.csv"),
  occupational = file.path(DIR$raw, "cohort_A_occupational.csv"),
  work_noise = file.path(DIR$raw, "cohort_A_work_noise.csv")
)

SEED <- 123L
N_WORKERS <- max(1L, future::availableCores() - 2L)
future::plan(future::multisession, workers = N_WORKERS)
progressr::handlers(global = TRUE)

COVARIATES <- c(
  "age", "sex", "education",
  "townsend", "residence", "ethnicity"
)

assert_columns <- function(data, required, object_name = deparse(substitute(data))) {
  missing <- setdiff(required, names(data))
  if (length(missing) > 0L) {
    stop(
      object_name, " is missing required columns: ",
      paste(missing, collapse = ", ")
    )
  }
  invisible(TRUE)
}

assert_unique_id <- function(data, id = "eid", object_name = deparse(substitute(data))) {
  assert_columns(data, id, object_name)
  if (anyDuplicated(data[[id]]) > 0L) {
    stop(object_name, " contains duplicated participant identifiers.")
  }
  invisible(TRUE)
}

prepare_covariates <- function(data) {
  assert_columns(data, COVARIATES)

  data[, age := as.numeric(age)]
  data[, townsend := as.numeric(townsend)]
  data[, sex := factor(sex)]
  data[, education := factor(education)]
  data[, residence := factor(residence)]
  data[, ethnicity := factor(ethnicity)]

  data
}

extract_glm_term <- function(model, term) {
  if (!inherits(model, "glm") || !isTRUE(model$converged)) {
    return(data.table(
      beta = NA_real_, se = NA_real_, OR = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, P_value = NA_real_
    ))
  }

  coef_table <- summary(model)$coefficients
  if (!term %in% rownames(coef_table)) {
    return(data.table(
      beta = NA_real_, se = NA_real_, OR = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, P_value = NA_real_
    ))
  }

  beta <- coef_table[term, "Estimate"]
  se <- coef_table[term, "Std. Error"]

  data.table(
    beta = beta,
    se = se,
    OR = exp(beta),
    CI_low = exp(beta - 1.96 * se),
    CI_high = exp(beta + 1.96 * se),
    P_value = coef_table[term, "Pr(>|z|)"]
  )
}

extract_lm_term <- function(model, term) {
  if (!inherits(model, "lm")) {
    return(data.table(
      beta = NA_real_, se = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, P_value = NA_real_
    ))
  }

  coef_table <- summary(model)$coefficients
  if (!term %in% rownames(coef_table)) {
    return(data.table(
      beta = NA_real_, se = NA_real_,
      CI_low = NA_real_, CI_high = NA_real_, P_value = NA_real_
    ))
  }

  beta <- coef_table[term, "Estimate"]
  se <- coef_table[term, "Std. Error"]

  data.table(
    beta = beta,
    se = se,
    CI_low = beta - 1.96 * se,
    CI_high = beta + 1.96 * se,
    P_value = coef_table[term, "Pr(>|t|)"]
  )
}

fit_binary_exposure <- function(
  data,
  outcome,
  exposure,
  covariates,
  minimum_group_n = 10L
) {
  variables <- unique(c(outcome, exposure, covariates))
  assert_columns(data, variables)

  model_data <- data[complete.cases(data[, ..variables]), ..variables]
  n_total <- nrow(model_data)
  n_exposed <- sum(model_data[[exposure]] == 1, na.rm = TRUE)
  n_unexposed <- sum(model_data[[exposure]] == 0, na.rm = TRUE)
  n_case <- sum(model_data[[outcome]] == 1, na.rm = TRUE)
  n_control <- sum(model_data[[outcome]] == 0, na.rm = TRUE)

  base_result <- data.table(
    Variable = exposure,
    N = n_total,
    N_exposed = n_exposed,
    N_unexposed = n_unexposed,
    N_case = n_case,
    N_control = n_control
  )

  if (min(n_exposed, n_unexposed, n_case, n_control) < minimum_group_n) {
    return(cbind(
      base_result,
      data.table(
        beta = NA_real_, se = NA_real_, OR = NA_real_,
        CI_low = NA_real_, CI_high = NA_real_, P_value = NA_real_,
        Status = "Insufficient group size"
      )
    ))
  }

  model_data[[outcome]] <- as.integer(model_data[[outcome]])
  model_data[[exposure]] <- as.numeric(model_data[[exposure]])

  fit <- tryCatch(
    glm(
      reformulate(c(exposure, covariates), response = outcome),
      family = binomial(),
      data = model_data
    ),
    error = function(e) NULL
  )

  result <- extract_glm_term(fit, exposure)
  result[, Status := ifelse(is.na(P_value), "Model failed", "OK")]
  cbind(base_result, result)
}

fit_continuous_exposure <- function(
  data,
  outcome,
  exposure,
  covariates,
  standardize_exposure = FALSE,
  minimum_n = 50L
) {
  variables <- unique(c(outcome, exposure, covariates))
  assert_columns(data, variables)

  model_data <- data[complete.cases(data[, ..variables]), ..variables]
  n_total <- nrow(model_data)
  n_case <- sum(model_data[[outcome]] == 1, na.rm = TRUE)
  n_control <- sum(model_data[[outcome]] == 0, na.rm = TRUE)

  base_result <- data.table(
    Variable = exposure,
    N = n_total,
    N_case = n_case,
    N_control = n_control
  )

  if (n_total < minimum_n || min(n_case, n_control) < 10L) {
    return(cbind(
      base_result,
      data.table(
        beta = NA_real_, se = NA_real_, OR = NA_real_,
        CI_low = NA_real_, CI_high = NA_real_, P_value = NA_real_,
        Status = "Insufficient group size"
      )
    ))
  }

  if (standardize_exposure) {
    exposure_sd <- sd(model_data[[exposure]], na.rm = TRUE)
    if (!is.finite(exposure_sd) || exposure_sd == 0) {
      return(cbind(
        base_result,
        data.table(
          beta = NA_real_, se = NA_real_, OR = NA_real_,
          CI_low = NA_real_, CI_high = NA_real_, P_value = NA_real_,
          Status = "No exposure variation"
        )
      ))
    }
    model_data[[exposure]] <- as.numeric(scale(model_data[[exposure]]))
  }

  fit <- tryCatch(
    glm(
      reformulate(c(exposure, covariates), response = outcome),
      family = binomial(),
      data = model_data
    ),
    error = function(e) NULL
  )

  result <- extract_glm_term(fit, exposure)
  result[, Status := ifelse(is.na(P_value), "Model failed", "OK")]
  cbind(base_result, result)
}

fit_linear_exposure <- function(
  data,
  outcome,
  exposure,
  covariates,
  minimum_n = 50L
) {
  variables <- unique(c(outcome, exposure, covariates))
  assert_columns(data, variables)

  model_data <- data[complete.cases(data[, ..variables]), ..variables]
  base_result <- data.table(
    Outcome = outcome,
    Exposure = exposure,
    N = nrow(model_data),
    N_exposed = sum(model_data[[exposure]] == 1, na.rm = TRUE)
  )

  if (nrow(model_data) < minimum_n ||
      length(unique(model_data[[exposure]])) < 2L ||
      sd(model_data[[outcome]]) == 0) {
    return(cbind(
      base_result,
      data.table(
        beta = NA_real_, se = NA_real_,
        CI_low = NA_real_, CI_high = NA_real_, P_value = NA_real_,
        Status = "Insufficient variation"
      )
    ))
  }

  model_data[[exposure]] <- as.numeric(model_data[[exposure]])

  fit <- tryCatch(
    lm(
      reformulate(c(exposure, covariates), response = outcome),
      data = model_data
    ),
    error = function(e) NULL
  )

  result <- extract_lm_term(fit, exposure)
  result[, Status := ifelse(is.na(P_value), "Model failed", "OK")]
  cbind(base_result, result)
}

parallel_scan <- function(items, analysis_function) {
  progressr::with_progress({
    progress <- progressr::progressor(along = items)
    result_list <- furrr::future_map(
      items,
      function(item) {
        result <- analysis_function(item)
        progress()
        result
      },
      .options = furrr::furrr_options(seed = TRUE)
    )
  })

  data.table::rbindlist(result_list, fill = TRUE)
}

nearest_centroid <- function(scores, centers) {
  scores <- as.matrix(scores)
  centers <- as.matrix(centers)

  distances <- vapply(
    seq_len(nrow(centers)),
    function(index) {
      rowSums((scores - matrix(
        centers[index, ],
        nrow = nrow(scores),
        ncol = ncol(scores),
        byrow = TRUE
      ))^2)
    },
    numeric(nrow(scores))
  )

  max.col(-distances, ties.method = "first")
}

count_binary_complete <- function(data, columns) {
  assert_columns(data, columns)
  values <- as.matrix(data[, ..columns])
  count <- rowSums(values == 1, na.rm = TRUE)
  complete <- rowSums(!is.na(values)) == length(columns)
  count[!complete] <- NA_integer_
  count
}

write_result <- function(data, filename) {
  data.table::fwrite(data, file.path(DIR$results, filename))
}
