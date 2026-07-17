# Multimorbidity clustering and matched control assignment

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

disease_variables <- retained_diseases$Variable
assert_columns(analysis, c("eid", "tinnitus", disease_variables))

cases <- analysis[tinnitus == 1L]
controls <- analysis[tinnitus == 0L]

case_matrix <- as.data.frame(cases[, ..disease_variables])
control_matrix <- as.data.frame(controls[, ..disease_variables])

if (anyNA(case_matrix) || anyNA(control_matrix)) {
  stop("Disease indicator matrices must contain complete binary values.")
}

if (!all(vapply(case_matrix, function(x) all(x %in% c(0, 1)), logical(1)))) {
  stop("Disease indicators must be coded as 0/1.")
}

set.seed(SEED)
pca_model <- prcomp(
  case_matrix,
  center = TRUE,
  scale. = FALSE
)

cumulative_variance <- cumsum(
  pca_model$sdev^2 / sum(pca_model$sdev^2)
)
n_components <- which(cumulative_variance >= 0.95)[1]
case_scores <- pca_model$x[, seq_len(n_components), drop = FALSE]

k_candidates <- 2:6
cluster_diagnostics <- rbindlist(lapply(k_candidates, function(k_value) {
  set.seed(SEED)
  fit <- kmeans(
    case_scores,
    centers = k_value,
    nstart = 25,
    iter.max = 30
  )

  data.table(
    k = k_value,
    total_within_sum_of_squares = fit$tot.withinss,
    between_sum_of_squares = fit$betweenss
  )
}))

write_result(cluster_diagnostics, "cluster_number_diagnostics.csv")

selected_k <- 3L

set.seed(SEED)
kmeans_model <- kmeans(
  case_scores,
  centers = selected_k,
  nstart = 25,
  iter.max = 30
)

raw_cluster <- kmeans_model$cluster
case_burden <- rowSums(case_matrix)

burden_by_cluster <- tapply(
  case_burden,
  raw_cluster,
  mean
)

frailty_cluster <- as.integer(names(which.max(burden_by_cluster)))
remaining_clusters <- setdiff(seq_len(selected_k), frailty_cluster)

cardiometabolic_codes <- c("I10", "E78", "I20", "E11", "E66")
cardiometabolic_variables <- retained_diseases[
  icd3 %in% cardiometabolic_codes,
  Variable
]

if (length(cardiometabolic_variables) > 0L) {
  cardiometabolic_score <- vapply(
    remaining_clusters,
    function(cluster_id) {
      mean(
        as.matrix(case_matrix[
          raw_cluster == cluster_id,
          cardiometabolic_variables,
          drop = FALSE
        ]),
        na.rm = TRUE
      )
    },
    numeric(1)
  )
  cardiometabolic_cluster <- remaining_clusters[
    which.max(cardiometabolic_score)
  ]
} else {
  cardiometabolic_cluster <- remaining_clusters[
    which.max(burden_by_cluster[as.character(remaining_clusters)])
  ]
}

isolated_cluster <- setdiff(
  seq_len(selected_k),
  c(frailty_cluster, cardiometabolic_cluster)
)

cluster_label_map <- data.table(
  raw_cluster = c(
    isolated_cluster,
    cardiometabolic_cluster,
    frailty_cluster
  ),
  subtype = c(
    "Isolated",
    "Cardiometabolic",
    "Frailty-predominant"
  )
)

case_assignments <- data.table(
  eid = cases$eid,
  tinnitus = 1L,
  raw_cluster = raw_cluster
)

case_assignments <- merge(
  case_assignments,
  cluster_label_map,
  by = "raw_cluster",
  all.x = TRUE
)

control_scores <- predict(
  pca_model,
  newdata = control_matrix
)[, seq_len(n_components), drop = FALSE]

control_raw_cluster <- nearest_centroid(
  control_scores,
  kmeans_model$centers
)

control_assignments <- data.table(
  eid = controls$eid,
  tinnitus = 0L,
  raw_cluster = control_raw_cluster
)

control_assignments <- merge(
  control_assignments,
  cluster_label_map,
  by = "raw_cluster",
  all.x = TRUE
)

all_assignments <- rbindlist(
  list(case_assignments, control_assignments),
  use.names = TRUE
)

write_result(case_assignments, "tinnitus_case_cluster_assignments.csv")
write_result(control_assignments, "control_stratum_assignments.csv")
write_result(all_assignments, "all_comorbidity_stratum_assignments.csv")

write_result(
  data.table(
    eid = cases$eid,
    as.data.table(case_scores)
  ),
  "tinnitus_case_pca_scores.csv"
)

cluster_model <- list(
  disease_variables = disease_variables,
  pca_model = pca_model,
  n_components = n_components,
  kmeans_centers = kmeans_model$centers,
  cluster_label_map = cluster_label_map,
  seed = SEED
)

saveRDS(
  cluster_model,
  file.path(DIR$derived, "multimorbidity_cluster_model.rds")
)

case_characteristics <- merge(
  cases,
  case_assignments[, .(eid, subtype)],
  by = "eid",
  all.x = TRUE
)

case_characteristics[, multimorbidity_count := rowSums(
  .SD == 1L
), .SDcols = disease_variables]

cluster_summary <- case_characteristics[
  ,
  .(
    N = .N,
    Percentage = 100 * .N / nrow(case_characteristics),
    Mean_disease_count = mean(multimorbidity_count),
    SD_disease_count = sd(multimorbidity_count),
    Median_disease_count = median(multimorbidity_count),
    IQR_disease_count = IQR(multimorbidity_count)
  ),
  by = subtype
]

write_result(cluster_summary, "cluster_summary.csv")

prevalence_results <- rbindlist(lapply(disease_variables, function(disease) {
  case_characteristics[
    ,
    .(
      N = .N,
      Cases = sum(get(disease) == 1L),
      Prevalence = mean(get(disease) == 1L)
    ),
    by = subtype
  ][, Disease := disease]
}), fill = TRUE)

disease_tests <- rbindlist(lapply(disease_variables, function(disease) {
  contingency <- table(
    case_characteristics$subtype,
    case_characteristics[[disease]]
  )

  p_value <- tryCatch(
    chisq.test(contingency, correct = FALSE)$p.value,
    error = function(e) NA_real_
  )

  data.table(
    Disease = disease,
    P_value = p_value
  )
}))

disease_tests[, FDR := p.adjust(P_value, method = "BH")]

prevalence_results <- merge(
  prevalence_results,
  disease_tests,
  by = "Disease",
  all.x = TRUE
)

prevalence_results <- merge(
  prevalence_results,
  retained_diseases[, .(Disease = Variable, icd3, disease_name)],
  by = "Disease",
  all.x = TRUE
)

write_result(
  prevalence_results,
  "disease_prevalence_by_cluster.csv"
)

write_result(
  disease_tests,
  "disease_prevalence_cluster_tests.csv"
)

anova_model <- aov(
  multimorbidity_count ~ subtype,
  data = case_characteristics
)
anova_result <- as.data.table(summary(anova_model)[[1]], keep.rownames = "Term")
write_result(anova_result, "multimorbidity_count_anova.csv")

tukey_result <- as.data.table(
  TukeyHSD(anova_model)$subtype,
  keep.rownames = "Comparison"
)
write_result(tukey_result, "multimorbidity_count_tukey.csv")

kruskal_result <- kruskal.test(
  multimorbidity_count ~ subtype,
  data = case_characteristics
)

write_result(
  data.table(
    Statistic = unname(kruskal_result$statistic),
    DF = unname(kruskal_result$parameter),
    P_value = kruskal_result$p.value
  ),
  "multimorbidity_count_kruskal.csv"
)

frequency_data <- case_characteristics[
  !is.na(tinnitus_frequency)
]

frequency_table <- frequency_data[
  ,
  .(N = .N),
  by = .(subtype, tinnitus_frequency)
]

frequency_table[
  ,
  Percentage := 100 * N / sum(N),
  by = subtype
]

write_result(
  frequency_table,
  "tinnitus_frequency_by_cluster.csv"
)

frequency_test <- chisq.test(
  table(
    frequency_data$subtype,
    frequency_data$tinnitus_frequency
  ),
  correct = FALSE
)

write_result(
  data.table(
    Statistic = unname(frequency_test$statistic),
    DF = unname(frequency_test$parameter),
    P_value = frequency_test$p.value
  ),
  "tinnitus_frequency_cluster_test.csv"
)

cat(
  "Clustering completed.\n",
  "Tinnitus cases clustered: ", nrow(case_assignments), "\n",
  "Principal components retained: ", n_components, "\n",
  sep = ""
)
