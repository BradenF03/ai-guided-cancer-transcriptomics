
# ============================================================
# PROJECT: Cancer Cell Line Transcriptomics
# DATASET: GSE114332
# SCRIPT 03: Filtering and Normalization
# PURPOSE: Remove low-expression genes and normalize counts
# ============================================================


# 1. Load required packages ----------------------------------

library(DESeq2)


# 2. Filter low-expression genes -----------------------------

# Retain genes with at least 10 raw counts
# in at least two cell lines.

keep <- rowSums(count_matrix >= 10) >= 2

filtered_counts <- count_matrix[keep, ]


# 3. Summarize filtering results -----------------------------

original_genes <- nrow(count_matrix)

retained_genes <- nrow(filtered_counts)

removed_genes <- original_genes - retained_genes

percent_retained <- retained_genes / original_genes * 100

filtering_summary <- data.frame(
  Original_Genes = original_genes,
  Retained_Genes = retained_genes,
  Removed_Genes = removed_genes,
  Percent_Retained = percent_retained
)

print(filtering_summary)


# 4. Construct the DESeq2 dataset ----------------------------

# Use an intercept-only design for exploratory analysis.
# No differential expression testing is performed here.

dds <- DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = sample_metadata,
  design = ~ 1
)


# 5. Estimate normalization factors --------------------------

# DESeq2 uses median-of-ratios normalization to account
# for differences in sequencing depth and RNA composition.

dds <- estimateSizeFactors(dds)

sizeFactors(dds)


# 6. Extract normalized counts -------------------------------

normalized_counts <- counts(
  dds,
  normalized = TRUE
)

head(normalized_counts)


# 7. Export normalization results ----------------------------

normalization_summary <- data.frame(
  Cell_Line = colnames(dds),
  Size_Factor = sizeFactors(dds)
)

write.csv(
  filtering_summary,
  "results/filtering_summary.csv",
  row.names = FALSE
)

write.csv(
  normalization_summary,
  "results/normalization_summary.csv",
  row.names = FALSE
)

write.csv(
  normalized_counts,
  "data/processed/normalized_counts.csv",
  row.names = TRUE
)

# Save the DESeq2 object for downstream analysis

saveRDS(
  dds,
  "data/processed/dds_normalized.rds"
)
