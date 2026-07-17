# Run the complete analysis workflow from the repository root.

project_root <- normalizePath(
  Sys.getenv("TINNITUS_PROJECT_ROOT", unset = "."),
  mustWork = FALSE
)

Sys.setenv(TINNITUS_PROJECT_ROOT = project_root)

analysis_scripts <- c(
  "01_cohort_A_cwas.R",
  "02_proteomics_and_mediation.R",
  "03_multimorbidity_clustering.R",
  "04_subtype_proteomics_followup.R",
  "05_cohort_B_clinical_extension.R",
  "06_lifestyle_analysis.R",
  "07_functional_enrichment.R"
)

for (script_name in analysis_scripts) {
  message("Running: ", script_name)
  source(
    file.path(project_root, "code", script_name),
    local = new.env(parent = globalenv()),
    echo = FALSE
  )
}

message("Analysis workflow completed.")
