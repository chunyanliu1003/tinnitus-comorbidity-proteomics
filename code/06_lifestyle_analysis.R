# Lifestyle coding and disease-lifestyle joint association analysis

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

psychosocial <- fread(FILE$psychosocial)
occupational <- fread(FILE$occupational)
work_noise <- fread(FILE$work_noise)

assert_unique_id(psychosocial, "eid", "psychosocial")
assert_unique_id(occupational, "eid", "occupational")
assert_unique_id(work_noise, "eid", "work_noise")

assert_columns(
  psychosocial,
  c(
    "eid",
    "p2020_i0", "p1920_i0", "p1950_i0",
    "p1960_i0", "p1970_i0", "p1990_i0",
    "p2000_i0", "p2030_i0", "p2040_i0"
  ),
  "psychosocial"
)

assert_columns(
  occupational,
  c(
    "eid", "p4836_i0", "p22038_i0", "p22039_i0",
    "p1180_i0", "p1239_i0", "p20117_i0",
    "p816_i0", "p826_i0", "p806_i0"
  ),
  "occupational"
)

noise_columns <- paste0("p22606_a", 0:39)
assert_columns(work_noise, c("eid", noise_columns), "work_noise")

lifestyle <- merge(
  psychosocial,
  occupational,
  by = "eid",
  all = TRUE
)

lifestyle <- merge(
  lifestyle,
  work_noise,
  by = "eid",
  all = TRUE
)

psychosocial_map <- c(
  p2020_i0 = "loneliness",
  p1920_i0 = "mood_swings",
  p1950_i0 = "sensitivity",
  p1960_i0 = "fed_up_feelings",
  p1970_i0 = "nervous",
  p1990_i0 = "tense",
  p2000_i0 = "worry_after_embarrassment",
  p2030_i0 = "guilty_feelings",
  p2040_i0 = "risk_taking"
)

for (source_name in names(psychosocial_map)) {
  target_name <- psychosocial_map[[source_name]]
  lifestyle[, (target_name) := fifelse(
    get(source_name) %in% c(-1, -3),
    NA_integer_,
    as.integer(get(source_name))
  )]
}

lifestyle[, loud_music := fcase(
  p4836_i0 == 0, 0L,
  p4836_i0 %in% c(11, 12, 13), 1L,
  default = NA_integer_
)]

lifestyle[, insufficient_activity := fifelse(
  is.na(p22038_i0) | is.na(p22039_i0),
  NA_integer_,
  as.integer((p22038_i0 + p22039_i0) < 600)
)]

lifestyle[, evening_chronotype := fcase(
  p1180_i0 %in% c(1, 2), 0L,
  p1180_i0 %in% c(3, 4), 1L,
  default = NA_integer_
)]

lifestyle[, current_smoking := fcase(
  p1239_i0 == 0, 0L,
  p1239_i0 %in% c(1, 2), 1L,
  default = NA_integer_
)]

lifestyle[, current_alcohol_use := fcase(
  p20117_i0 %in% c(2, 3), 0L,
  p20117_i0 == 1, 1L,
  default = NA_integer_
)]

lifestyle[, heavy_manual_work := fcase(
  p816_i0 == 1, 0L,
  p816_i0 %in% c(2, 3, 4), 1L,
  default = NA_integer_
)]

lifestyle[, shift_work := fcase(
  p826_i0 == 1, 0L,
  p826_i0 %in% c(2, 3, 4), 1L,
  default = NA_integer_
)]

lifestyle[, prolonged_standing := fcase(
  p806_i0 == 1, 0L,
  p806_i0 %in% c(2, 3, 4), 1L,
  default = NA_integer_
)]

noise_matrix <- as.matrix(lifestyle[, ..noise_columns])
noise_matrix[noise_matrix == -121] <- NA

first_nonmissing <- apply(
  noise_matrix,
  1,
  function(values) {
    observed <- values[!is.na(values)]
    if (length(observed) == 0L) NA_real_ else observed[1]
  }
)

lifestyle[, workplace_noise := fcase(
  first_nonmissing == 0, 0L,
  first_nonmissing %in% c(-141, -131), 1L,
  default = NA_integer_
)]

lifestyle_variables <- c(
  "insufficient_activity",
  "heavy_manual_work",
  "shift_work",
  "prolonged_standing",
  "evening_chronotype",
  "loud_music",
  "workplace_noise",
  "loneliness",
  "mood_swings",
  "sensitivity",
  "fed_up_feelings",
  "nervous",
  "tense",
  "worry_after_embarrassment",
  "guilty_feelings",
  "risk_taking",
  "current_smoking",
  "current_alcohol_use"
)

lifestyle <- lifestyle[
  ,
  c("eid", lifestyle_variables),
  with = FALSE
]

joint_data <- merge(
  analysis,
  lifestyle,
  by = "eid",
  all.x = TRUE
)

disease_variables <- retained_diseases$Variable

fit_joint_model <- function(data, disease, lifestyle_variable) {
  variables <- unique(c(
    "tinnitus", disease, lifestyle_variable, COVARIATES
  ))

  model_data <- data[
    complete.cases(data[, ..variables]),
    ..variables
  ]

  model_data[, joint_group := fcase(
    get(disease) == 0L & get(lifestyle_variable) == 0L, "D0_L0",
    get(disease) == 0L & get(lifestyle_variable) == 1L, "D0_L1",
    get(disease) == 1L & get(lifestyle_variable) == 0L, "D1_L0",
    get(disease) == 1L & get(lifestyle_variable) == 1L, "D1_L1",
    default = NA_character_
  )]

  model_data <- model_data[!is.na(joint_group)]
  model_data[, joint_group := factor(
    joint_group,
    levels = c("D0_L0", "D0_L1", "D1_L0", "D1_L1")
  )]

  group_counts <- table(model_data$joint_group)

  base_result <- data.table(
    Disease = disease,
    Lifestyle = lifestyle_variable,
    N = nrow(model_data),
    N_D0_L0 = unname(group_counts["D0_L0"]),
    N_D0_L1 = unname(group_counts["D0_L1"]),
    N_D1_L0 = unname(group_counts["D1_L0"]),
    N_D1_L1 = unname(group_counts["D1_L1"])
  )

  if (any(group_counts < 10L)) {
    return(cbind(
      base_result,
      data.table(
        OR_D0_L1 = NA_real_,
        P_D0_L1 = NA_real_,
        OR_D1_L0 = NA_real_,
        P_D1_L0 = NA_real_,
        OR_D1_L1 = NA_real_,
        P_D1_L1 = NA_real_,
        Interaction_P = NA_real_,
        Status = "Insufficient group size"
      )
    ))
  }

  model_data <- prepare_covariates(model_data)

  fit_group <- tryCatch(
    glm(
      reformulate(
        c("joint_group", COVARIATES),
        response = "tinnitus"
      ),
      family = binomial(),
      data = model_data
    ),
    error = function(e) NULL
  )

  fit_interaction <- tryCatch(
    glm(
      reformulate(
        c(
          paste0(disease, "*", lifestyle_variable),
          COVARIATES
        ),
        response = "tinnitus"
      ),
      family = binomial(),
      data = model_data
    ),
    error = function(e) NULL
  )

  group_01 <- extract_glm_term(fit_group, "joint_groupD0_L1")
  group_10 <- extract_glm_term(fit_group, "joint_groupD1_L0")
  group_11 <- extract_glm_term(fit_group, "joint_groupD1_L1")

  interaction_term <- paste0(disease, ":", lifestyle_variable)
  interaction_result <- extract_glm_term(
    fit_interaction,
    interaction_term
  )

  cbind(
    base_result,
    data.table(
      OR_D0_L1 = group_01$OR,
      P_D0_L1 = group_01$P_value,
      OR_D1_L0 = group_10$OR,
      P_D1_L0 = group_10$P_value,
      OR_D1_L1 = group_11$OR,
      P_D1_L1 = group_11$P_value,
      Interaction_P = interaction_result$P_value,
      Status = "OK"
    )
  )
}

joint_grid <- CJ(
  Disease = disease_variables,
  Lifestyle = lifestyle_variables,
  unique = TRUE
)

joint_results <- parallel_scan(
  seq_len(nrow(joint_grid)),
  function(index) {
    fit_joint_model(
      data = joint_data,
      disease = joint_grid$Disease[index],
      lifestyle_variable = joint_grid$Lifestyle[index]
    )
  }
)

joint_results[
  ,
  FDR_D1_L0_global := p.adjust(P_D1_L0, method = "BH")
]

joint_results[
  ,
  FDR_D1_L0_within_lifestyle := p.adjust(P_D1_L0, method = "BH"),
  by = Lifestyle
]

joint_results[
  ,
  Interaction_FDR_global := p.adjust(Interaction_P, method = "BH")
]

joint_results[
  ,
  Excess_risk_not_detected_under_favorable_lifestyle := (
    !is.na(OR_D1_L0) &
      !is.na(P_D1_L0) &
      (P_D1_L0 >= 0.05 | OR_D1_L0 < 1)
  )
]

write_result(
  joint_results,
  "disease_lifestyle_joint_associations.csv"
)

lifestyle_summary <- joint_results[
  ,
  .(
    Diseases_without_detected_excess_risk = sum(
      Excess_risk_not_detected_under_favorable_lifestyle,
      na.rm = TRUE
    ),
    Significant_interactions = sum(
      Interaction_FDR_global < 0.05,
      na.rm = TRUE
    )
  ),
  by = Lifestyle
]

write_result(
  lifestyle_summary,
  "disease_lifestyle_summary.csv"
)

cat(
  "Lifestyle analysis completed.\n",
  "Disease-lifestyle combinations: ", nrow(joint_results), "\n",
  sep = ""
)
