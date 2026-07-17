# Metadata files

Place the following non-participant-level mapping files in this directory.

## `disease_dictionary.csv`

Required columns:

| Column | Description |
|---|---|
| `variable` | Binary disease indicator variable used in the analysis dataset |
| `date_variable` | Corresponding first-diagnosis-date variable |
| `icd3` | Three-character ICD-10 category |
| `disease_name` | Human-readable disease name |
| `include_both_sexes` | Indicator for inclusion in the non-sex-specific CWAS |

Example:

```csv
variable,date_variable,icd3,disease_name,include_both_sexes
disease_001,date_001,H91,Other hearing loss,TRUE
```

## `protein_gene_mapping.csv`

Required columns:

| Column | Description |
|---|---|
| `Protein` | Protein variable name used in the proteomic dataset |
| `GeneSymbol` | Human gene symbol |
| `ENTREZID` | Entrez Gene identifier |

Example:

```csv
Protein,GeneSymbol,ENTREZID
protein_001,GENE1,1001
```
