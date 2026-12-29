# --------------------------------------------------
# GSE114332 Annotation and Methodology Audit
# --------------------------------------------------

# 1. Load required package

library(GEOquery)

# 2. Retrieve GEO series metadata

geo_series <- getGEO(
  "GSE114332",
  GSEMatrix = TRUE,
  getGPL = FALSE
)

# 3. Extract sample-level metadata

geo_metadata <- Biobase::pData(geo_series[[1]])

# 4. Extract relevant GEO sample information

geo_sample_info <- data.frame(
  GEO_Accession = geo_metadata$geo_accession,
  Sample_Title = geo_metadata$title,
  Cell_Line = geo_metadata[["cell line:ch1"]],
  Cell_Type = geo_metadata[["cell type:ch1"]],
  Instrument = geo_metadata$instrument_model,
  Library_Selection = geo_metadata$library_selection,
  Library_Source = geo_metadata$library_source,
  Library_Strategy = geo_metadata$library_strategy
)

# 5. Standardize cell-line identifiers for matching

geo_sample_info$Match_ID <- toupper(
  gsub("[^A-Za-z0-9]", "", geo_sample_info$Cell_Line)
)

dataset_match_ids <- toupper(
  gsub("[^A-Za-z0-9]", "", colnames(count_matrix))
)

# 6. Match expression samples to GEO metadata

geo_match_index <- match(
  dataset_match_ids,
  geo_sample_info$Match_ID
)

# 7. Construct sample identity audit table

sample_identity_audit <- data.frame(
  Dataset_Cell_Line = colnames(count_matrix),
  Match_ID = dataset_match_ids,
  GEO_Cell_Line = geo_sample_info$Cell_Line[geo_match_index],
  GEO_Accession = geo_sample_info$GEO_Accession[geo_match_index],
  GEO_Cell_Type = geo_sample_info$Cell_Type[geo_match_index]
)

# 8. Classify sample matching status

sample_identity_audit$Match_Status <- ifelse(
  is.na(geo_match_index),
  "Unmatched",
  "Matched"
)

# 9. Incorporate original sample metadata

sample_identity_audit$Original_Group <-
  sample_metadata[
    sample_identity_audit$Dataset_Cell_Line,
    "Group"
  ]

sample_identity_audit$Total_Counts <-
  sample_metadata[
    sample_identity_audit$Dataset_Cell_Line,
    "Total_Counts"
  ]

sample_identity_audit$Low_Depth <-
  sample_metadata[
    sample_identity_audit$Dataset_Cell_Line,
    "Low_Depth"
  ]

# 10. Preserve original study methodology

methodology_fields <- c(
  "instrument_model",
  "library_selection",
  "extract_protocol_ch1",
  "extract_protocol_ch1.1",
  "data_processing",
  "data_processing.1",
  "data_processing.2",
  "data_processing.3",
  "data_processing.4"
)

methodology_audit <- unique(
  geo_metadata[, methodology_fields]
)

# 11. Convert methodology into a readable table

methodology_summary <- data.frame(
  Parameter = methodology_fields,
  Description = unlist(
    methodology_audit[1, ],
    use.names = FALSE
  )
)

# 12. Document proposed sample identity matches

proposed_sample_matches <- data.frame(
  Dataset_Cell_Line = c("EEC16", "HEY"),
  Proposed_GEO_Cell_Line = c("EEC116", "HeyA8"),
  Proposed_GEO_Accession = c(
    "GSM3139691",
    "GSM3139688"
  ),
  Verification_Status = c(
    "Unverified",
    "Unverified"
  ),
  Reason = c(
    "Possible typographical discrepancy",
    "Possible cell-line naming discrepancy"
  )
)

# 14. Construct original gene annotation table

gene_annotation_audit <- data.frame(
  Original_Ensembl_ID = expression_data$Geneid,
  Original_Gene_Symbol = expression_data$Genename,
  Chromosome = expression_data$Chr,
  Start = expression_data$Start,
  End = expression_data$End,
  Strand = expression_data$Strand,
  Length = expression_data$Length
)

# 15. Extract stable Ensembl gene identifiers

gene_annotation_audit$Stable_Ensembl_ID <- sub(
  "\\.[0-9]+$",
  "",
  gene_annotation_audit$Original_Ensembl_ID
)

# 16. Record gene filtering status

gene_annotation_audit$Passed_Filter <-
  gene_annotation_audit$Original_Ensembl_ID %in%
  rownames(filtered_counts)

# 17. Load gene annotation packages

library(AnnotationDbi)
library(org.Hs.eg.db)
library(biomaRt)

# 18. Validate stable Ensembl identifier format

gene_annotation_audit$Standard_ID_Format <- grepl(
  "^ENSG[0-9]{11}$",
  gene_annotation_audit$Stable_Ensembl_ID
)

# 19. Investigate nonstandard Ensembl identifiers

nonstandard_ids <- gene_annotation_audit[
  !gene_annotation_audit$Standard_ID_Format,
]

# 20. Select candidate genes for annotation verification

candidate_gene_ids <- c(
  pecam1_id,
  mal2_id,
  mal2_as1_id,
  tsix_id,
  xist_id
)

candidate_gene_audit <- gene_annotation_audit[
  match(
    candidate_gene_ids,
    gene_annotation_audit$Original_Ensembl_ID
  ),
]

# 21. Retrieve available Ensembl identifiers

available_ensembl_ids <- AnnotationDbi::keys(
  org.Hs.eg.db,
  keytype = "ENSEMBL"
)

candidate_gene_audit$In_OrgDb <-
  candidate_gene_audit$Stable_Ensembl_ID %in%
  available_ensembl_ids

# 22. Retrieve candidate gene reference annotations

candidate_reference_annotations <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = candidate_gene_audit$Stable_Ensembl_ID[
    candidate_gene_audit$In_OrgDb
  ],
  columns = c(
    "SYMBOL",
    "GENENAME",
    "ENTREZID",
    "GENETYPE"
  ),
  keytype = "ENSEMBL"
)

# 23. Classify pseudoautosomal Y identifiers

gene_annotation_audit$PAR_Y <- grepl(
  "_PAR_Y$",
  gene_annotation_audit$Original_Ensembl_ID
)

gene_annotation_audit$Identifier_Category <- ifelse(
  gene_annotation_audit$PAR_Y,
  "Pseudoautosomal Y",
  ifelse(
    gene_annotation_audit$Standard_ID_Format,
    "Standard Ensembl",
    "Other"
  )
)

# 24. Evaluate annotation database coverage

gene_annotation_audit$In_OrgDb <-
  gene_annotation_audit$Stable_Ensembl_ID %in%
  available_ensembl_ids

# 25. Calculate annotation coverage by filtering status

annotation_coverage <- table(
  gene_annotation_audit$Passed_Filter,
  gene_annotation_audit$In_OrgDb
)

annotation_coverage_percent <- prop.table(
  annotation_coverage,
  margin = 1
) * 100

# 26. Select identifiers represented in OrgDb

queryable_gene_ids <-
  gene_annotation_audit$Stable_Ensembl_ID[
    gene_annotation_audit$In_OrgDb
  ]

# 27. Retrieve genome-wide reference annotations

reference_gene_annotations <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = queryable_gene_ids,
  columns = c(
    "SYMBOL",
    "GENENAME",
    "ENTREZID",
    "GENETYPE"
  ),
  keytype = "ENSEMBL"
)

# 28. Calculate annotation mapping multiplicity

mapping_counts <- table(
  reference_gene_annotations$ENSEMBL
)

# 29. Identify ambiguous annotation mappings

ambiguous_gene_ids <- names(
  mapping_counts[mapping_counts > 1]
)

ambiguous_annotations <- reference_gene_annotations[
  reference_gene_annotations$ENSEMBL %in%
    ambiguous_gene_ids,
]

# 30. Rank identifiers by mapping multiplicity

ranked_mapping_counts <- sort(
  mapping_counts,
  decreasing = TRUE
)

most_ambiguous_ids <- names(
  ranked_mapping_counts[
    ranked_mapping_counts == max(mapping_counts)
  ]
)

# 31. Assign mapping counts to original genomic features

gene_annotation_audit$Mapping_Count <- as.integer(
  mapping_counts[
    gene_annotation_audit$Stable_Ensembl_ID
  ]
)

gene_annotation_audit$Mapping_Count[
  is.na(gene_annotation_audit$Mapping_Count)
] <- 0

# 32. Classify annotation mapping status

gene_annotation_audit$Mapping_Status <- ifelse(
  gene_annotation_audit$Mapping_Count == 0,
  "Unmapped",
  ifelse(
    gene_annotation_audit$Mapping_Count == 1,
    "Unique",
    "Ambiguous"
  )
)

# 33. Summarize mapping status by filtering status

mapping_status_summary <- table(
  gene_annotation_audit$Passed_Filter,
  gene_annotation_audit$Mapping_Status
)

mapping_status_percent <- prop.table(
  mapping_status_summary,
  margin = 1
) * 100

# 34. Extract unambiguous reference annotations

unique_reference_annotations <-
  reference_gene_annotations[
    !reference_gene_annotations$ENSEMBL %in%
      ambiguous_gene_ids,
  ]

stopifnot(
  anyDuplicated(
    unique_reference_annotations$ENSEMBL
  ) == 0
)

# 35. Match unique reference annotations

reference_match_index <- match(
  gene_annotation_audit$Stable_Ensembl_ID,
  unique_reference_annotations$ENSEMBL
)

# 36. Incorporate unique reference annotations

gene_annotation_audit$Reference_Symbol <-
  unique_reference_annotations$SYMBOL[
    reference_match_index
  ]

gene_annotation_audit$Reference_Gene_Name <-
  unique_reference_annotations$GENENAME[
    reference_match_index
  ]

gene_annotation_audit$Entrez_ID <-
  unique_reference_annotations$ENTREZID[
    reference_match_index
  ]

gene_annotation_audit$Reference_Gene_Type <-
  unique_reference_annotations$GENETYPE[
    reference_match_index
  ]

# 37. Compare original and reference gene symbols

gene_annotation_audit$Symbol_Status <- ifelse(
  is.na(gene_annotation_audit$Reference_Symbol),
  "Not comparable",
  ifelse(
    gene_annotation_audit$Original_Gene_Symbol ==
      gene_annotation_audit$Reference_Symbol,
    "Agreement",
    "Discrepancy"
  )
)

# 38. Calculate gene-symbol agreement

symbol_agreement_summary <- table(
  gene_annotation_audit$Passed_Filter,
  gene_annotation_audit$Symbol_Status
)

symbol_agreement_percent <- prop.table(
  symbol_agreement_summary,
  margin = 1
) * 100

# 39. Calculate discrepancy rate among comparable genes

comparable_symbol_counts <- table(
  gene_annotation_audit$Passed_Filter,
  gene_annotation_audit$Symbol_Status
)[, c("Agreement", "Discrepancy")]

comparable_symbol_percent <- prop.table(
  comparable_symbol_counts,
  margin = 1
) * 100

# 40. Extract gene-symbol discrepancies

symbol_discrepancies <- gene_annotation_audit[
  which(
    gene_annotation_audit$Symbol_Status ==
      "Discrepancy"
  ),
]

# 41. Summarize reference gene types

gene_type_summary <- table(
  gene_annotation_audit$Passed_Filter,
  gene_annotation_audit$Reference_Gene_Type,
  useNA = "ifany"
)

# 42. Calculate reference gene-type proportions

gene_type_percent <- prop.table(
  gene_type_summary,
  margin = 1
) * 100

# 43. Calculate retention rates by gene type

gene_type_retention <- data.frame(
  Gene_Type = colnames(gene_type_summary),
  Original_Count = as.integer(
    colSums(gene_type_summary)
  ),
  Retained_Count = as.integer(
    gene_type_summary["TRUE", ]
  ),
  Excluded_Count = as.integer(
    gene_type_summary["FALSE", ]
  )
)

gene_type_retention$Gene_Type[
  is.na(gene_type_retention$Gene_Type)
] <- "Unassigned"

gene_type_retention$Retention_Percent <-
  (
    gene_type_retention$Retained_Count /
      gene_type_retention$Original_Count
  ) * 100

gene_type_retention <- gene_type_retention[
  order(
    gene_type_retention$Retention_Percent,
    decreasing = TRUE
  ),
]

# 44. Audit annotations of the top 50 variable genes

top50_annotation_index <- match(
  top_gene_annotations$Ensembl_ID,
  gene_annotation_audit$Original_Ensembl_ID
)

stopifnot(
  !anyNA(top50_annotation_index)
)

top50_annotation_audit <- data.frame(
  Rank = seq_len(nrow(top_gene_annotations)),
  Ensembl_ID = top_gene_annotations$Ensembl_ID,
  Original_Symbol = top_gene_annotations$Gene_Symbol,
  Variance = top_gene_annotations$Variance,
  Reference_Symbol =
    gene_annotation_audit$Reference_Symbol[
      top50_annotation_index
    ],
  Reference_Gene_Type =
    gene_annotation_audit$Reference_Gene_Type[
      top50_annotation_index
    ],
  Mapping_Status =
    gene_annotation_audit$Mapping_Status[
      top50_annotation_index
    ],
  Symbol_Status =
    gene_annotation_audit$Symbol_Status[
      top50_annotation_index
    ]
)

# 45. Identify top variable gene symbol discrepancies

top50_discrepancies <- top50_annotation_audit[
  which(
    top50_annotation_audit$Symbol_Status ==
      "Discrepancy"
  ),
]

# 46. Generate updated gene display symbols

gene_annotation_audit$Display_Symbol <- ifelse(
  gene_annotation_audit$Mapping_Status == "Unique" &
    !is.na(gene_annotation_audit$Reference_Symbol) &
    nzchar(gene_annotation_audit$Reference_Symbol),
  gene_annotation_audit$Reference_Symbol,
  gene_annotation_audit$Original_Gene_Symbol
)

top50_annotation_audit$Display_Symbol <-
  gene_annotation_audit$Display_Symbol[
    top50_annotation_index
  ]

# 47. Create reusable gene display label function

get_gene_labels <- function(gene_ids) {
  
  label_index <- match(
    gene_ids,
    gene_annotation_audit$Original_Ensembl_ID
  )
  
  stopifnot(!anyNA(label_index))
  
  labels <- gene_annotation_audit$Display_Symbol[
    label_index
  ]
  
  duplicate_labels <- duplicated(labels) |
    duplicated(labels, fromLast = TRUE)
  
  labels[duplicate_labels] <- paste0(
    labels[duplicate_labels],
    " (",
    gene_ids[duplicate_labels],
    ")"
  )
  
  stopifnot(!anyNA(labels))
  stopifnot(anyDuplicated(labels) == 0)
  
  return(labels)
}

# 48. Generate updated heatmap gene labels

updated_full_labels <- get_gene_labels(
  rownames(heatmap_scaled)
)

# 49. Compare original and updated heatmap labels

heatmap_label_comparison <- data.frame(
  Ensembl_ID = rownames(heatmap_scaled),
  Original_Label = top50_annotation_audit$Original_Symbol[
    match(
      rownames(heatmap_scaled),
      top50_annotation_audit$Ensembl_ID
    )
  ],
  Updated_Label = updated_full_labels
)

heatmap_label_comparison$Label_Changed <-
  heatmap_label_comparison$Original_Label !=
  heatmap_label_comparison$Updated_Label

# 50. Export completed gene annotation audit

write.csv(
  gene_annotation_audit,
  file = "results/gene_annotation_audit.csv",
  row.names = FALSE
)

write.csv(
  ambiguous_annotations,
  file = "results/ambiguous_gene_annotations.csv",
  row.names = FALSE
)

write.csv(
  symbol_discrepancies,
  file = "results/gene_symbol_discrepancies.csv",
  row.names = FALSE
)

write.csv(
  gene_type_retention,
  file = "results/gene_type_retention.csv",
  row.names = FALSE
)

write.csv(
  top50_annotation_audit,
  file = "results/top50_annotation_audit.csv",
  row.names = FALSE
)

write.csv(
  heatmap_label_comparison,
  file = "results/heatmap_label_comparison.csv",
  row.names = FALSE
)

# 51. Preserve annotation database provenance

annotation_database_metadata <-
  AnnotationDbi::metadata(org.Hs.eg.db)

annotation_database_metadata <- rbind(
  annotation_database_metadata,
  data.frame(
    name = "Package_Version",
    value = as.character(
      packageVersion("org.Hs.eg.db")
    )
  )
)

write.csv(
  annotation_database_metadata,
  file = "results/annotation_database_metadata.csv",
  row.names = FALSE
)

# 52. Generate updated labels for reduced heatmaps

updated_reduced_labels <- get_gene_labels(
  rownames(heatmap_scaled_reduced)
)

updated_independent_labels <- get_gene_labels(
  rownames(heatmap_scaled_independent)
)

# 53. Regenerate heatmap of all 20 cell lines

library(pheatmap)

heatmap_full_updated <- pheatmap(
  heatmap_scaled,
  scale = "none",
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "ward.D2",
  annotation_col = heatmap_annotation,
  annotation_colors = annotation_colors,
  color = heatmap_colors,
  breaks = heatmap_breaks,
  labels_row = updated_full_labels,
  fontsize_row = 7,
  fontsize_col = 9,
  main = "Top 50 Variable Genes - All Cell Lines"
)

# 54. Regenerate fixed reduced heatmap

heatmap_reduced_updated <- pheatmap(
  heatmap_scaled_reduced,
  scale = "none",
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "ward.D2",
  annotation_col = heatmap_annotation_reduced,
  annotation_colors = annotation_colors,
  color = heatmap_colors,
  breaks = heatmap_breaks,
  labels_row = updated_reduced_labels,
  fontsize_row = 7,
  fontsize_col = 9,
  main = "Original Top 50 Genes - Reduced Dataset"
)

# 55. Regenerate independently ranked heatmap

heatmap_independent_updated <- pheatmap(
  heatmap_scaled_independent,
  scale = "none",
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "ward.D2",
  annotation_col = heatmap_annotation_reduced,
  annotation_colors = annotation_colors,
  color = heatmap_colors,
  breaks = heatmap_breaks,
  labels_row = updated_independent_labels,
  fontsize_row = 7,
  fontsize_col = 9,
  main = "Re-ranked Top 50 Genes - Reduced Dataset"
)

# 56. Validate clustering reproducibility

clustering_validation <- data.frame(
  Heatmap = c(
    "Full dataset",
    "Fixed reduced dataset",
    "Re-ranked reduced dataset"
  ),
  
  Gene_Clustering_Identical = c(
    identical(
      heatmap_full$tree_row,
      heatmap_full_updated$tree_row
    ),
    identical(
      heatmap_reduced$tree_row,
      heatmap_reduced_updated$tree_row
    ),
    identical(
      heatmap_independent$tree_row,
      heatmap_independent_updated$tree_row
    )
  ),
  
  Sample_Clustering_Identical = c(
    identical(
      heatmap_full$tree_col,
      heatmap_full_updated$tree_col
    ),
    identical(
      heatmap_reduced$tree_col,
      heatmap_reduced_updated$tree_col
    ),
    identical(
      heatmap_independent$tree_col,
      heatmap_independent_updated$tree_col
    )
  )
)

# 57. Export updated heatmaps

ggplot2::ggsave(
  filename = "figures/Heatmap_top50_all_cell_lines_updated.png",
  plot = heatmap_full_updated$gtable,
  width = 10,
  height = 12,
  dpi = 300
)

ggplot2::ggsave(
  filename = "figures/Heatmap_top50_fixed_reduced_updated.png",
  plot = heatmap_reduced_updated$gtable,
  width = 10,
  height = 12,
  dpi = 300
)

ggplot2::ggsave(
  filename = "figures/Heatmap_top50_independent_reduced_updated.png",
  plot = heatmap_independent_updated$gtable,
  width = 10,
  height = 12,
  dpi = 300
)

# 58. Export clustering validation results

write.csv(
  clustering_validation,
  file = "results/heatmap_clustering_validation.csv",
  row.names = FALSE
)

# --------------------------------------------------
# Export GEO metadata and methodology audit
# --------------------------------------------------

write.csv(
  geo_metadata,
  "results/GEO_original_metadata.csv",
  row.names = FALSE
)

write.csv(
  proposed_sample_matches,
  "results/proposed_sample_matches.csv",
  row.names = FALSE
)

write.csv(
  sample_identity_audit,
  "results/sample_identity_audit.csv",
  row.names = FALSE
)

write.csv(
  methodology_summary,
  "results/study_methodology.csv",
  row.names = FALSE
)
