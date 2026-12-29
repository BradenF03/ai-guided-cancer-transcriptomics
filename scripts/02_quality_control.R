
# ============================================================
# PROJECT: Cancer Cell Line Transcriptomics
# DATASET: GSE114332
# SCRIPT 02: Quality Control and Sample Annotation
# PURPOSE: Assess data integrity and prepare sample metadata
# ============================================================


# 1. Separate counts from gene annotations -------------------

count_matrix <- as.matrix(expression_data[, 8:27])

# Assign Ensembl gene identifiers to matrix rows

rownames(count_matrix) <- expression_data$Geneid


# 2. Assess data integrity -----------------------------------

sum(is.na(count_matrix))
sum(count_matrix < 0)
all(count_matrix == round(count_matrix))
sum(duplicated(rownames(count_matrix)))
range(count_matrix)

# Stop the analysis if essential integrity checks fail

stopifnot(
  !anyNA(count_matrix),
  all(count_matrix >= 0),
  all(count_matrix == round(count_matrix)),
  !anyDuplicated(rownames(count_matrix))
)


# 3. Calculate quality-control metrics -----------------------

library_sizes <- colSums(count_matrix)

detected_genes <- colSums(count_matrix > 0)

qc_summary <- data.frame(
  Cell_Line = colnames(count_matrix),
  Total_Counts = library_sizes,
  Detected_Genes = detected_genes
)

# Sort samples by total counts

qc_summary <- qc_summary[
  order(qc_summary$Total_Counts),
]

print(qc_summary)


# 4. Visualize sequencing depth ------------------------------

barplot(
  library_sizes,
  las = 2,
  main = "Total Gene Counts per Cell Line",
  ylab = "Total Raw Read Counts",
  cex.names = 0.7
)

barplot(
  library_sizes,
  las = 2,
  log = "y",
  main = "Sequencing Depth Across Cell Lines",
  ylab = "Total Raw Counts (log scale)",
  cex.names = 0.7
)


# 5. Create sample metadata ----------------------------------

# Broad biological classifications are provisional.
# Detailed histotypes will be verified against source records.

sample_metadata <- data.frame(
  
  Cell_Line = colnames(count_matrix),
  
  Tissue = c(
    "Ovary", "Ovary",
    "Fallopian tube", "Fallopian tube",
    "Endometriosis",
    rep("Ovary", 12),
    rep("Breast", 3)
  ),
  
  Group = c(
    rep("Gynecologic comparison", 5),
    rep("Ovarian cancer", 12),
    "Breast cancer",
    "Breast comparison",
    "Breast cancer"
  ),
  
  Total_Counts = colSums(count_matrix),
  
  Detected_Genes = colSums(count_matrix > 0)
)


# 6. Flag low-depth samples ----------------------------------

# FT33 and FT246 have substantially fewer total counts
# and detected genes than the remaining cell lines.
# Retain them for the full analysis and perform a separate
# sensitivity analysis without them later.

sample_metadata$Low_Depth <-
  sample_metadata$Cell_Line %in% c("FT33", "FT246")

rownames(sample_metadata) <- sample_metadata$Cell_Line


# 7. Verify sample alignment ---------------------------------

stopifnot(
  identical(
    colnames(count_matrix),
    rownames(sample_metadata)
  )
)

print(sample_metadata)


# 8. Export processed data and QC results --------------------

write.csv(
  sample_metadata,
  "data/processed/sample_metadata.csv",
  row.names = FALSE
)

write.csv(
  count_matrix,
  "data/processed/gene_counts.csv",
  row.names = TRUE
)

write.csv(
  qc_summary,
  "results/quality_control_summary.csv",
  row.names = FALSE
)
