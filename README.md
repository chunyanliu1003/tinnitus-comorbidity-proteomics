# Integrating Comorbidity and Proteomics in Tinnitus

This repository contains the R analysis code supporting the study **“Integrating Comorbidity and Proteomics in Tinnitus: Association Atlas and Clustering Analysis.”**

The analytical workflow integrates:

- a comorbidity-wide association study of tinnitus;
- plasma proteome-wide association analyses;
- disease–protein–tinnitus mediation analyses;
- multimorbidity-based tinnitus clustering;
- subtype-specific proteomic and longitudinal analyses;
- clinical phenotypic analyses in an independent extension cohort;
- lifestyle analyses; and
- functional enrichment analyses.

## Repository structure

```text
.
├── README.md
├── run_all.R
├── code/
│   ├── 00_setup_and_helpers.R
│   ├── 01_cohort_A_cwas.R
│   ├── 02_proteomics_and_mediation.R
│   ├── 03_multimorbidity_clustering.R
│   ├── 04_subtype_proteomics_followup.R
│   ├── 05_cohort_B_clinical_extension.R
│   ├── 06_lifestyle_analysis.R
│   └── 07_functional_enrichment.R
├── data_raw/
│   └── README.md
├── metadata/
│   └── README.md
├── data_derived/
├── results/
└── figures/
```

Participant-level source data are not included in this repository. The analysis scripts expect authorized users to place input datasets in `data_raw/` and supporting dictionaries in `metadata/`.

## Software requirements

The analyses were designed for **R 4.3.1**.

Required CRAN packages:

```r
install.packages(c(
  "data.table",
  "readxl",
  "writexl",
  "future",
  "furrr",
  "progressr",
  "lavaan"
))
```

Packages required for functional enrichment:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "clusterProfiler",
  "org.Hs.eg.db"
))
```

For reproducibility, record the package versions used in the local computational environment with:

```r
sessionInfo()
```

## Data preparation

Create the following directories if they are not already present:

```text
data_raw/
metadata/
data_derived/
results/
figures/
```

Place the required input datasets in `data_raw/` and the mapping files in `metadata/`. Expected filenames and required variables are documented in:

- [`data_raw/README.md`](data_raw/README.md)
- [`metadata/README.md`](metadata/README.md)

The repository uses anonymized participant identifiers and generic filenames. Do not commit participant-level data, access credentials, tokens, local configuration files, or other restricted information.

## Running the analyses

From the repository root, run the complete workflow with:

```r
source("run_all.R")
```

Alternatively, run the scripts individually in the following order:

1. `code/01_cohort_A_cwas.R`
2. `code/02_proteomics_and_mediation.R`
3. `code/03_multimorbidity_clustering.R`
4. `code/04_subtype_proteomics_followup.R`
5. `code/05_cohort_B_clinical_extension.R`
6. `code/06_lifestyle_analysis.R`
7. `code/07_functional_enrichment.R`

Each analysis script loads the shared configuration and helper functions from `code/00_setup_and_helpers.R`.

By default, the repository root is the current working directory. It can also be set explicitly:

```r
Sys.setenv(
  TINNITUS_PROJECT_ROOT = "/path/to/tinnitus-comorbidity-proteomics"
)
```

Then run:

```r
source(file.path(
  Sys.getenv("TINNITUS_PROJECT_ROOT"),
  "run_all.R"
))
```

## Analysis workflow

### 1. Comorbidity-wide association study

`01_cohort_A_cwas.R`:

- constructs baseline disease indicators using diagnosis dates;
- defines tinnitus status from the baseline questionnaire;
- fits covariate-adjusted logistic regression models across eligible ICD-10 disease categories;
- applies Benjamini–Hochberg false discovery rate correction;
- retains significant diseases meeting the prespecified case-count criterion;
- performs sex-stratified sensitivity analyses; and
- calculates disease correlation matrices among tinnitus cases.

### 2. Proteomic and mediation analyses

`02_proteomics_and_mediation.R`:

- excludes proteins with more than 20% missing values;
- evaluates associations between plasma protein levels and tinnitus;
- evaluates associations between retained diseases and tinnitus-associated proteins; and
- fits disease–protein–tinnitus structural equation models using the WLSMV estimator.

### 3. Multimorbidity clustering

`03_multimorbidity_clustering.R`:

- applies principal component analysis to the binary disease matrix among tinnitus cases;
- retains components explaining at least 95% of cumulative variance;
- performs three-cluster K-means clustering;
- assigns clinically interpretable subtype labels;
- projects non-tinnitus participants into the case-derived PCA space;
- assigns controls to the nearest case-derived cluster centroid; and
- compares disease burden and tinnitus frequency across subtypes.

### 4. Subtype proteomics and longitudinal outcomes

`04_subtype_proteomics_followup.R`:

- compares tinnitus cases with non-tinnitus controls within the same comorbidity-pattern stratum;
- evaluates subtype-specific protein associations; and
- evaluates baseline proteins in relation to persistent versus resolved tinnitus at follow-up.

### 5. Clinical phenotypic extension

`05_cohort_B_clinical_extension.R`:

- assesses associations between selected comorbidities and tinnitus phenotypic features;
- applies age- and sex-adjusted logistic regression;
- evaluates prespecified cardiometabolic and frailty-predominant clinical groups; and
- calculates disease correlation matrices in the clinical extension cohort.

### 6. Lifestyle analysis

`06_lifestyle_analysis.R`:

- derives prespecified lifestyle and occupational variables;
- evaluates joint disease–lifestyle associations with tinnitus;
- fits disease-by-lifestyle interaction models; and
- applies multiple-testing correction.

### 7. Functional enrichment

`07_functional_enrichment.R`:

- performs Gene Ontology enrichment;
- performs KEGG pathway enrichment; and
- exports mapped protein lists for external STRING and Cytoscape analyses.

## Main outputs

Generated files are written to `results/`. Key outputs include:

```text
cwas_all_diseases.csv
cwas_retained_diseases.csv
cwas_sex_stratified.csv
tinnitus_protein_associations.csv
tinnitus_key_proteins.csv
disease_key_protein_associations.csv
disease_protein_tinnitus_mediation.csv
tinnitus_case_cluster_assignments.csv
control_stratum_assignments.csv
disease_prevalence_by_cluster.csv
subtype_specific_protein_associations.csv
subtype_longitudinal_protein_associations.csv
clinical_disease_tinnitus_feature_associations.csv
clinical_subtype_feature_associations.csv
disease_lifestyle_joint_associations.csv
```

Intermediate analysis datasets and fitted models are written to `data_derived/`.

## Statistical conventions

- Logistic regression models report odds ratios with 95% confidence intervals.
- Multiple testing is controlled using the Benjamini–Hochberg false discovery rate.
- Diseases are retained for downstream analyses when they meet both the statistical significance and minimum case-count criteria specified in the analysis code.
- Proteins are analyzed on the Olink NPX scale unless otherwise stated.
- PCA is fitted in tinnitus cases with centering and without variance scaling.
- Non-tinnitus controls are projected using the case-derived PCA transformation and assigned to the nearest case-derived K-means centroid.
- Longitudinal analyses are restricted to participants with tinnitus at baseline and non-missing follow-up outcome data.

## Data availability

UK Biobank data are available to approved researchers through the UK Biobank access procedures. Data from the independent clinical extension cohort are governed by the corresponding ethics approvals, participant consent, institutional policies, and data-use agreements. This repository therefore provides analysis code and data specifications but does not redistribute participant-level data.

## Citation

Please cite the accompanying manuscript when using this code:

> *Integrating Comorbidity and Proteomics in Tinnitus: Association Atlas and Clustering Analysis.*

The complete journal citation should be added after publication.

## Disclaimer

The scripts assume that input variables have been prepared according to the schemas documented in this repository. Users should verify sample counts, coding conventions, missing-data handling, model convergence, and output consistency within their authorized analysis environment.
