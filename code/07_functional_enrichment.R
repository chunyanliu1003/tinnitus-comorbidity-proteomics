# Functional enrichment for tinnitus-associated protein sets

source(file.path(
  Sys.getenv("TINNITUS_PROJECT_ROOT", unset = "."),
  "code", "00_setup_and_helpers.R"
))

required_enrichment_packages <- c(
  "clusterProfiler", "org.Hs.eg.db"
)

missing_packages <- required_enrichment_packages[
  !vapply(
    required_enrichment_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0L) {
  stop(
    "Install the following packages before running enrichment: ",
    paste(missing_packages, collapse = ", ")
  )
}

key_proteins <- fread(file.path(
  DIR$results,
  "tinnitus_key_proteins.csv"
))

subtype_results <- fread(file.path(
  DIR$results,
  "subtype_specific_protein_associations.csv"
))

protein_to_gene <- fread(file.path(
  DIR$metadata,
  "protein_gene_mapping.csv"
))

assert_columns(
  protein_to_gene,
  c("Protein", "GeneSymbol", "ENTREZID"),
  "protein_to_gene"
)

run_enrichment <- function(protein_set, analysis_name) {
  mapping <- unique(
    protein_to_gene[Protein %in% protein_set]
  )

  entrez_ids <- unique(mapping$ENTREZID)
  entrez_ids <- entrez_ids[!is.na(entrez_ids)]

  if (length(entrez_ids) < 3L) {
    warning("Too few mapped genes for ", analysis_name)
    return(invisible(NULL))
  }

  go_result <- clusterProfiler::enrichGO(
    gene = entrez_ids,
    OrgDb = org.Hs.eg.db::org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  kegg_result <- clusterProfiler::enrichKEGG(
    gene = entrez_ids,
    organism = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  )

  go_table <- as.data.table(as.data.frame(go_result))
  kegg_table <- as.data.table(as.data.frame(kegg_result))

  parse_ratio <- function(ratio_text) {
    numerator <- as.numeric(sub("/.*", "", ratio_text))
    denominator <- as.numeric(sub(".*/", "", ratio_text))
    numerator / denominator
  }

  if (nrow(go_table) > 0L) {
    go_table[, EnrichmentFactor :=
      parse_ratio(GeneRatio) / parse_ratio(BgRatio)]

    go_table <- go_table[
      p.adjust < 0.05 &
        EnrichmentFactor >= 2
    ]
  }

  if (nrow(kegg_table) > 0L) {
    kegg_table[, EnrichmentFactor :=
      parse_ratio(GeneRatio) / parse_ratio(BgRatio)]

    kegg_table <- kegg_table[
      p.adjust < 0.05 &
        EnrichmentFactor >= 2
    ]
  }

  fwrite(
    go_table,
    file.path(
      DIR$results,
      paste0("enrichment_GO_", analysis_name, ".csv")
    )
  )

  fwrite(
    kegg_table,
    file.path(
      DIR$results,
      paste0("enrichment_KEGG_", analysis_name, ".csv")
    )
  )

  invisible(list(GO = go_table, KEGG = kegg_table))
}

run_enrichment(
  key_proteins$Protein,
  "overall_tinnitus"
)

for (subtype_name in unique(subtype_results$Subtype)) {
  subtype_proteins <- subtype_results[
    Subtype == subtype_name &
      P_value < 5e-3,
    Protein
  ]

  safe_name <- gsub("[^A-Za-z0-9]+", "_", subtype_name)

  run_enrichment(
    subtype_proteins,
    paste0("subtype_", safe_name)
  )
}

# STRING interaction retrieval and Cytoscape visualization are external steps.
# Export the mapped gene lists below and use a confidence threshold of 0.7.

overall_ppi_input <- unique(
  protein_to_gene[
    Protein %in% key_proteins$Protein,
    .(Protein, GeneSymbol)
  ]
)

fwrite(
  overall_ppi_input,
  file.path(DIR$results, "ppi_input_overall_tinnitus.csv")
)

for (subtype_name in unique(subtype_results$Subtype)) {
  subtype_proteins <- subtype_results[
    Subtype == subtype_name &
      P_value < 5e-3,
    Protein
  ]

  ppi_input <- unique(
    protein_to_gene[
      Protein %in% subtype_proteins,
      .(Protein, GeneSymbol)
    ]
  )

  safe_name <- gsub("[^A-Za-z0-9]+", "_", subtype_name)

  fwrite(
    ppi_input,
    file.path(
      DIR$results,
      paste0("ppi_input_subtype_", safe_name, ".csv")
    )
  )
}
