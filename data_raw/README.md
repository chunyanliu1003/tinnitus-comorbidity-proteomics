# Input data

Participant-level datasets are not distributed with this repository.

Authorized users should place the following files in this directory. Column names are case-sensitive.

## `cohort_A_baseline.csv`

Required columns:

| Column | Description |
|---|---|
| `eid` | Anonymized participant identifier |
| `assessment_date` | Baseline assessment date in an R-readable date format |
| `tinnitus_response` | Baseline tinnitus questionnaire response |

## `cohort_A_disease_dates.csv`

Required columns:

- `eid`
- one diagnosis-date column for every disease listed in `metadata/disease_dictionary.csv`

Each diagnosis-date column should contain the first recorded diagnosis date or a missing value.

## `cohort_A_covariates.csv`

Required columns:

| Column | Description |
|---|---|
| `eid` | Anonymized participant identifier |
| `age` | Age at baseline |
| `sex` | Sex |
| `education` | Education category |
| `townsend` | Townsend deprivation index |
| `residence` | Residence category |
| `ethnicity` | Ethnicity category |

## `cohort_A_proteomics.csv`

Required columns:

- `eid`
- one column per protein

Protein columns should contain Olink normalized protein expression values.

## `cohort_A_followup.csv`

Required columns:

| Column | Description |
|---|---|
| `eid` | Anonymized participant identifier |
| `currently_suffering_tinnitus` | `1` for persistent tinnitus and `0` for resolved tinnitus |

## `cohort_B_clinical.xlsx`

The first worksheet must contain:

```text
id
age_at_enrollment
sex
migraine
history_headache
allergic_rhinitis_history
sinusitis_history
hypertension
coronary_heart_disease
dyslipidemia
diabetes
cerebrovascular_disease
thyroid_dysfunction
cervical_spondylosis
autoimmune_diseases
tinnitus_frequency
cranial_tinnitus
tinnitus_hyperacusis
tinnitus_hearing_difficulty
tinnitus_aural_fullness
tinnitus_vertigo
```

Binary disease and phenotype indicators should use `0` and `1`, with missing values represented as blank cells or `NA`.

## `cohort_A_psychosocial.csv`

Required columns:

```text
eid
p2020_i0
p1920_i0
p1950_i0
p1960_i0
p1970_i0
p1990_i0
p2000_i0
p2030_i0
p2040_i0
```

## `cohort_A_occupational.csv`

Required columns:

```text
eid
p4836_i0
p22038_i0
p22039_i0
p1180_i0
p1239_i0
p20117_i0
p816_i0
p826_i0
p806_i0
```

## `cohort_A_work_noise.csv`

Required columns:

- `eid`
- `p22606_a0` through `p22606_a39`

## Confidentiality

Do not commit participant-level datasets to GitHub. The repository `.gitignore` excludes the contents of this directory while retaining this documentation file.
