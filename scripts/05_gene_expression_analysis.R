# Individual Gene Expression Analysis
# Dataset: GSE114332
# Purpose: Investigate selected highly variable genes
# and their sensitivity to sample exclusion.

library(DESeq2)
library(ggplot2)

# 1. Identify the Ensembl ID associated with PECAM1

pecam1_id <- expression_data$Geneid[
  expression_data$Genename == "PECAM1"
]

# 2. Extract PECAM1 expression across all cell lines

pecam1_expression <- vst_matrix[pecam1_id, ]

# 3. Extract raw PECAM1 counts

pecam1_raw <- counts(
  dds,
  normalized = FALSE
)[pecam1_id, ]

# 4. Extract normalized PECAM1 counts

pecam1_normalized <- counts(
  dds,
  normalized = TRUE
)[pecam1_id, ]

# 5. Construct PECAM1 expression table

pecam1_data <- data.frame(
  Cell_Line = names(pecam1_expression),
  Raw_Count = unname(pecam1_raw),
  Normalized_Count = unname(pecam1_normalized),
  VST_Expression = unname(pecam1_expression)
)

# 6. Add biological and sequencing information

pecam1_data$Group <-
  sample_metadata[pecam1_data$Cell_Line, "Group"]

pecam1_data$Total_Counts <-
  sample_metadata[pecam1_data$Cell_Line, "Total_Counts"]

pecam1_data$Low_Depth <-
  sample_metadata[pecam1_data$Cell_Line, "Low_Depth"]

pecam1_data$Size_Factor <-
  sizeFactors(dds)[pecam1_data$Cell_Line]

# 7. Calculate percentage of total counts assigned to PECAM1

pecam1_data$Percent_Total_Counts <-
  (pecam1_data$Raw_Count /
     pecam1_data$Total_Counts) * 100

# 8. Calculate sample-specific normalization multipliers

pecam1_data$Normalization_Multiplier <-
  1 / pecam1_data$Size_Factor

# 9. Plot variance-stabilized PECAM1 expression

pecam1_plot <- ggplot(
  pecam1_data,
  aes(
    x = reorder(Cell_Line, VST_Expression),
    y = VST_Expression,
    fill = Group
  )
) +
  geom_col(
    aes(color = Low_Depth),
    linewidth = 0.8
  ) +
  scale_fill_manual(values = annotation_colors$Group) +
  scale_color_manual(
    values = c("FALSE" = "transparent", "TRUE" = "black"),
    labels = c("FALSE" = "Retained", "TRUE" = "Low depth")
  ) +
  coord_flip() +
  labs(
    title = "PECAM1 Expression Across Cell Lines",
    subtitle = "Black outlines indicate low-depth samples",
    x = "Cell Line",
    y = "Variance-Stabilized Expression",
    fill = "Group",
    color = "Sample Status"
  ) +
  theme_bw()

print(pecam1_plot)

# 10. Export PECAM1 expression plot

ggsave(
  filename = "figures/PECAM1_expression.png",
  plot = pecam1_plot,
  width = 10,
  height = 8,
  dpi = 300
)

# 11. Export PECAM1 expression measurements

write.csv(
  pecam1_data,
  file = "results/PECAM1_expression.csv",
  row.names = FALSE
)

# 12. Isolate the effect of sample exclusion

pecam1_exclusion_only <- pecam1_expression[
  !names(pecam1_expression) %in% c("FT33", "FT246")
]

# 13. Extract PECAM1 expression after reprocessing

pecam1_reprocessed <- assay(vsd_reduced)[pecam1_id, ]

# 14. Compare variance across preprocessing scenarios

variance_original <- var(pecam1_expression)

variance_exclusion <- var(pecam1_exclusion_only)

variance_reprocessed <- var(pecam1_reprocessed)

# 15. Summarize variance across the three scenarios

pecam1_variance_comparison <- data.frame(
  Scenario = c(
    "Original dataset",
    "Sample exclusion only",
    "Exclusion and reprocessing"
  ),
  Sample_Count = c(20, 18, 18),
  Variance = c(
    variance_original,
    variance_exclusion,
    variance_reprocessed
  )
)

# 16. Calculate variance reduction relative to the original dataset

pecam1_variance_comparison$Percent_Reduction <-
  (
    (variance_original -
       pecam1_variance_comparison$Variance) /
      variance_original
  ) * 100

# 17. Quantify the individual effects of preprocessing

exclusion_effect <- variance_exclusion - variance_original

reprocessing_effect <- variance_reprocessed - variance_exclusion

overall_effect <- variance_reprocessed - variance_original

# 18. Calculate relative contributions to net variance change

exclusion_contribution <-
  (exclusion_effect / overall_effect) * 100

reprocessing_contribution <-
  (reprocessing_effect / overall_effect) * 100

# 19. Export PECAM1 variance sensitivity analysis

write.csv(
  pecam1_variance_comparison,
  file = "results/PECAM1_variance_comparison.csv",
  row.names = FALSE
)

# --------------------------------------------------
# MAL2 and MAL2-AS1 expression analysis
# --------------------------------------------------

# 20. Identify independently verified Ensembl IDs

mal2_id <- "ENSG00000147676.13"

mal2_as1_id <- "ENSG00000253972.5"

# Verify that both identifiers exist in our matrix

stopifnot(mal2_id %in% rownames(vst_matrix))

stopifnot(mal2_as1_id %in% rownames(vst_matrix))

# 21. Extract expression profiles for both genes

mal2_expression <- vst_matrix[mal2_id, ]

mal2_as1_expression <- vst_matrix[mal2_as1_id, ]

mal2_reprocessed <- assay(vsd_reduced)[mal2_id, ]

mal2_as1_reprocessed <- assay(vsd_reduced)[mal2_as1_id, ]

# 22. Construct MAL2 and MAL2-AS1 comparison table

mal2_comparison <- data.frame(
  Cell_Line = names(mal2_expression),
  MAL2 = unname(mal2_expression),
  MAL2_AS1 = unname(mal2_as1_expression)
)

# 23. Add biological classifications and sample status

mal2_comparison$Group <-
  sample_metadata[mal2_comparison$Cell_Line, "Group"]

mal2_comparison$Low_Depth <-
  sample_metadata[mal2_comparison$Cell_Line, "Low_Depth"]

# 24. Plot the relationship between MAL2 and MAL2-AS1

mal2_scatterplot <- ggplot(
  mal2_comparison,
  aes(x = MAL2, y = MAL2_AS1)
) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = FALSE,
    color = "grey40",
    linetype = "dashed"
  ) +
  geom_point(
    aes(color = Group, shape = Low_Depth),
    size = 3
  ) +
  scale_color_manual(
    values = annotation_colors$Group
  ) +
  scale_shape_manual(
    values = c("FALSE" = 16, "TRUE" = 17),
    labels = c("FALSE" = "Retained", "TRUE" = "Low depth")
  ) +
  labs(
    title = "MAL2 and MAL2-AS1 Expression",
    subtitle = "Full dataset: 20 cell lines",
    x = "MAL2 (VST expression)",
    y = "MAL2-AS1 (VST expression)",
    color = "Group",
    shape = "Sample Status"
  ) +
  theme_bw()

print(mal2_scatterplot)

# 25. Export MAL2 and MAL2-AS1 scatterplot

ggsave(
  filename = "figures/MAL2_MAL2-AS1_correlation.png",
  plot = mal2_scatterplot,
  width = 9,
  height = 7,
  dpi = 300
)

# 26. Exclude low-depth samples without reprocessing

mal2_exclusion_only <- mal2_comparison[
  !mal2_comparison$Low_Depth,
]

# 27. Compare correlation across preprocessing scenarios

cor_original <- cor(
  mal2_expression,
  mal2_as1_expression,
  method = "pearson"
)

cor_exclusion <- cor(
  mal2_exclusion_only$MAL2,
  mal2_exclusion_only$MAL2_AS1,
  method = "pearson"
)

cor_reprocessed <- cor(
  mal2_reprocessed,
  mal2_as1_reprocessed,
  method = "pearson"
)

# 28. Summarize correlation sensitivity

mal2_correlation_comparison <- data.frame(
  Scenario = c(
    "Original dataset",
    "Sample exclusion only",
    "Exclusion and reprocessing"
  ),
  Sample_Count = c(20, 18, 18),
  Pearson_R = c(
    cor_original,
    cor_exclusion,
    cor_reprocessed
  )
)

# 29. Quantify changes in correlation

cor_exclusion_effect <- cor_exclusion - cor_original

cor_reprocessing_effect <- cor_reprocessed - cor_exclusion

cor_overall_effect <- cor_reprocessed - cor_original

# 30. Isolate ovarian cancer cell lines

mal2_ovarian <- mal2_comparison[
  mal2_comparison$Group == "Ovarian cancer",
]

# 31. Calculate correlation within ovarian cancer

cor_ovarian <- cor(
  mal2_ovarian$MAL2,
  mal2_ovarian$MAL2_AS1,
  method = "pearson"
)

# 32. Add within-group correlation to our results

mal2_correlation_comparison <- rbind(
  mal2_correlation_comparison,
  data.frame(
    Scenario = "Ovarian cancer only (original VST)",
    Sample_Count = nrow(mal2_ovarian),
    Pearson_R = cor_ovarian
  )
)

# 33. Export MAL2 and MAL2-AS1 analysis

write.csv(
  mal2_correlation_comparison,
  file = "results/MAL2_correlation_comparison.csv",
  row.names = FALSE
)

write.csv(
  mal2_comparison,
  file = "results/MAL2_MAL2-AS1_expression.csv",
  row.names = FALSE
)

# --------------------------------------------------
# Reusable gene expression function
# --------------------------------------------------

# 34. Define a function for individual gene analysis

get_gene_expression <- function(gene_id) {
  
  if (length(gene_id) != 1) {
    stop("Please provide exactly one Ensembl ID.")
  }
  
  if (!gene_id %in% rownames(vst_matrix)) {
    stop("Gene ID not found in the filtered dataset.")
  }
  
  raw <- counts(dds, normalized = FALSE)[gene_id, ]
  
  normalized <- counts(dds, normalized = TRUE)[gene_id, ]
  
  expression <- vst_matrix[gene_id, ]
  
  stopifnot(
    identical(names(raw), names(normalized)),
    identical(names(raw), names(expression))
  )
  
  gene_data <- data.frame(
    Cell_Line = names(expression),
    Raw_Count = unname(raw),
    Normalized_Count = unname(normalized),
    VST_Expression = unname(expression)
  )
  
  gene_data$Group <-
    sample_metadata[gene_data$Cell_Line, "Group"]
  
  gene_data$Total_Counts <-
    sample_metadata[gene_data$Cell_Line, "Total_Counts"]
  
  gene_data$Low_Depth <-
    sample_metadata[gene_data$Cell_Line, "Low_Depth"]
  
  gene_data$Size_Factor <-
    sizeFactors(dds)[gene_data$Cell_Line]
  
  gene_data$Percent_Total_Counts <-
    (gene_data$Raw_Count / gene_data$Total_Counts) * 100
  
  gene_data$Normalization_Multiplier <-
    1 / gene_data$Size_Factor
  
  stopifnot(!anyNA(gene_data))
  
  return(gene_data)
  
}

# --------------------------------------------------
# TSIX expression analysis
# --------------------------------------------------

# 35. Identify TSIX and generate expression table

tsix_id <- "ENSG00000270641.1"

tsix_data <- get_gene_expression(tsix_id)

# 36. Rank cell lines by TSIX expression

tsix_ranked <- tsix_data[
  order(tsix_data$VST_Expression, decreasing = TRUE),
]

# 37. Visualize TSIX expression distribution

tsix_histogram <- ggplot(
  tsix_data,
  aes(x = VST_Expression)
) +
  geom_histogram(
    aes(fill = Low_Depth),
    binwidth = 1,
    boundary = 0,
    color = "black"
  ) +
  scale_fill_manual(
    values = c(
      "FALSE" = "steelblue",
      "TRUE" = "orange"
    ),
    labels = c(
      "FALSE" = "Retained",
      "TRUE" = "Low depth"
    )
  ) +
  labs(
    title = "Distribution of TSIX Expression",
    subtitle = "Full dataset: 20 cell lines",
    x = "Variance-Stabilized Expression",
    y = "Number of Cell Lines",
    fill = "Sample Status"
  ) +
  theme_bw()

print(tsix_histogram)

# 38. Assign exploratory TSIX expression categories

tsix_data$Expression_Category <- cut(
  tsix_data$VST_Expression,
  breaks = c(-Inf, 5, 10, Inf),
  labels = c("Low", "Intermediate", "High")
)

# 39. Export TSIX expression analysis

write.csv(
  tsix_data,
  file = "results/TSIX_expression.csv",
  row.names = FALSE
)

ggsave(
  filename = "figures/TSIX_expression_distribution.png",
  plot = tsix_histogram,
  width = 9,
  height = 6,
  dpi = 300
)

# --------------------------------------------------
# XIST expression investigation
# --------------------------------------------------

# 40. Extract XIST from the unfiltered count matrix

xist_id <- "ENSG00000229807.10"

xist_raw <- count_matrix[xist_id, ]

# 41. Compare original TSIX and XIST raw counts

stopifnot(
  identical(names(xist_raw), tsix_data$Cell_Line)
)

tsix_xist_raw <- data.frame(
  Cell_Line = tsix_data$Cell_Line,
  Group = tsix_data$Group,
  TSIX_Raw = tsix_data$Raw_Count,
  XIST_Raw = unname(xist_raw),
  Low_Depth = tsix_data$Low_Depth
)

# 42. Classify XIST expression detection

tsix_xist_raw$XIST_Detected <-
  tsix_xist_raw$XIST_Raw > 0

tsix_xist_raw$TSIX_Category <-
  tsix_data$Expression_Category

# 43. Evaluate alternative XIST detection thresholds

xist_detection_sensitivity <- data.frame(
  Minimum_Counts = c(1, 2, 3, 5, 10),
  
  Detected_Samples = c(
    sum(xist_raw >= 1),
    sum(xist_raw >= 2),
    sum(xist_raw >= 3),
    sum(xist_raw >= 5),
    sum(xist_raw >= 10)
  )
)

xist_detection_sensitivity$Percent_Detected <-
  (xist_detection_sensitivity$Detected_Samples /
     length(xist_raw)) * 100

# 44. Incorporate TSIX variance-stabilized expression

stopifnot(
  identical(tsix_xist_raw$Cell_Line, tsix_data$Cell_Line)
)

tsix_xist_raw$TSIX_VST <- tsix_data$VST_Expression

# 45. Visualize the TSIX-XIST expression relationship

tsix_xist_plot <- ggplot(
  tsix_xist_raw,
  aes(x = TSIX_VST, y = XIST_Raw)
) +
  geom_vline(
    xintercept = c(5, 10),
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_hline(
    yintercept = 3,
    linetype = "dotted",
    color = "grey50"
  ) +
  geom_point(
    aes(color = Group, shape = Low_Depth),
    size = 3
  ) +
  scale_color_manual(
    values = annotation_colors$Group
  ) +
  scale_shape_manual(
    values = c("FALSE" = 16, "TRUE" = 17),
    labels = c("FALSE" = "Retained", "TRUE" = "Low depth")
  ) +
  labs(
    title = "TSIX Expression and XIST Detection",
    subtitle = "Exploratory analysis of 20 cell lines",
    x = "TSIX (Variance-Stabilized Expression)",
    y = "XIST (Raw Counts)",
    color = "Group",
    shape = "Sample Status"
  ) +
  theme_bw()

print(tsix_xist_plot)

# 46. Extract TSIX expression across processing scenarios

tsix_original <- vst_matrix[tsix_id, ]

tsix_exclusion_only <- tsix_original[
  !names(tsix_original) %in% c("FT33", "FT246")
]

tsix_reprocessed <- assay(vsd_reduced)[tsix_id, ]

stopifnot(
  identical(
    names(tsix_exclusion_only),
    names(tsix_reprocessed)
  )
)

# 47. Summarize TSIX variance sensitivity

tsix_variance_comparison <- data.frame(
  Scenario = c(
    "Original dataset",
    "Sample exclusion only",
    "Exclusion and reprocessing"
  ),
  Sample_Count = c(
    length(tsix_original),
    length(tsix_exclusion_only),
    length(tsix_reprocessed)
  ),
  Variance = c(
    var(tsix_original),
    var(tsix_exclusion_only),
    var(tsix_reprocessed)
  )
)

tsix_variance_comparison$Percent_Change <-
  (
    tsix_variance_comparison$Variance /
      tsix_variance_comparison$Variance[1] - 1
  ) * 100

# 48. Quantify individual contributions to TSIX variance

tsix_exclusion_effect <-
  var(tsix_exclusion_only) - var(tsix_original)

tsix_reprocessing_effect <-
  var(tsix_reprocessed) - var(tsix_exclusion_only)

tsix_overall_effect <-
  var(tsix_reprocessed) - var(tsix_original)

# 49. Calculate percentage contributions

tsix_exclusion_contribution <-
  (tsix_exclusion_effect / tsix_overall_effect) * 100

tsix_reprocessing_contribution <-
  (tsix_reprocessing_effect / tsix_overall_effect) * 100

# 50. Export TSIX and XIST analysis

write.csv(
  tsix_xist_raw,
  file = "results/TSIX_XIST_expression.csv",
  row.names = FALSE
)

write.csv(
  xist_detection_sensitivity,
  file = "results/XIST_detection_sensitivity.csv",
  row.names = FALSE
)

write.csv(
  tsix_variance_comparison,
  file = "results/TSIX_variance_comparison.csv",
  row.names = FALSE
)

ggsave(
  filename = "figures/TSIX_XIST_expression.png",
  plot = tsix_xist_plot,
  width = 9,
  height = 7,
  dpi = 300
)
