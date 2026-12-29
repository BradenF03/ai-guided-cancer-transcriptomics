# ============================================================
# PROJECT: Cancer Cell Line Transcriptomics
# DATASET: GSE114332
# SCRIPT 04: Exploratory Transcriptomic Analysis
# PURPOSE: Variance stabilization, PCA and clustering
# ============================================================

# 1. Load required packages

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)

# 2. Load normalized DESeq2 object

dds <- readRDS("data/processed/dds_normalized.rds")

# 3. Perform variance stabilizing transformation

vsd <- varianceStabilizingTransformation(
  dds,
  blind = TRUE
)

# 4. Perform principal component analysis

plotPCA(
  vsd,
  intgroup = "Group"
)

# 5. Extract PCA results

pca_data <- plotPCA(
  vsd,
  intgroup = "Group",
  returnData = TRUE
)

# 6. Calculate variance percentages for axis labels

percent_var <- round(
  100 * attr(pca_data, "percentVar"),
  1
)

# 7. Create a customized PCA plot

pca_plot <- ggplot(
  pca_data,
  aes(x = PC1, y = PC2, color = Group)
) +
  geom_point(size = 3) +
  geom_text_repel(
    aes(label = name),
    size = 3,
    show.legend = FALSE,
    max.overlaps = Inf,
    seed = 42
  ) +
  xlab(paste0("PC1: ", percent_var[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var[2], "% variance")) +
  ggtitle("PCA of Breast and Ovarian Cell Lines") +
  theme_bw() +
  coord_fixed()

print(pca_plot)

# 8. Export PCA figure

ggsave(
  filename = "figures/PCA_all_cell_lines.png",
  plot = pca_plot,
  width = 10,
  height = 7,
  units = "in",
  dpi = 300
)

# 9. Sensitivity analysis excluding low-depth samples

excluded_samples <- c("FT33", "FT246")

keep_samples <- !colnames(dds) %in% excluded_samples

dds_reduced <- dds[, keep_samples]

# 10. Recalculate normalization factors

dds_reduced <- estimateSizeFactors(dds_reduced)

# 11. Perform variance stabilization on reduced dataset

vsd_reduced <- varianceStabilizingTransformation(
  dds_reduced,
  blind = TRUE
)

# 12. Perform PCA on reduced dataset

pca_data_reduced <- plotPCA(
  vsd_reduced,
  intgroup = "Group",
  returnData = TRUE
)

# 13. Calculate reduced PCA variance percentages

percent_var_reduced <- round(
  100 * attr(pca_data_reduced, "percentVar"),
  1
)

# 14. Create reduced PCA plot

pca_plot_reduced <- ggplot(
  pca_data_reduced,
  aes(x = PC1, y = PC2, color = Group)
) +
  geom_point(size = 3) +
  geom_text_repel(
    aes(label = name),
    size = 3,
    show.legend = FALSE,
    max.overlaps = Inf,
    seed = 42
  ) +
  xlab(paste0("PC1: ", percent_var_reduced[1], "% variance")) +
  ylab(paste0("PC2: ", percent_var_reduced[2], "% variance")) +
  ggtitle("PCA Excluding FT33 and FT246") +
  theme_bw() +
  coord_fixed()

print(pca_plot_reduced)

# 15. Export reduced PCA figure

ggsave(
  filename = "figures/PCA_excluding_low_depth.png",
  plot = pca_plot_reduced,
  width = 10,
  height = 7,
  units = "in",
  dpi = 300
)

# 16. Extract variance-stabilized expression matrices

vst_matrix <- assay(vsd)

vst_matrix_reduced <- assay(vsd_reduced)

# 17. Transpose expression matrices for sample clustering

vst_transposed <- t(vst_matrix)

vst_transposed_reduced <- t(vst_matrix_reduced)

# 18. Calculate pairwise Euclidean distances

sample_distances <- dist(
  vst_transposed,
  method = "euclidean"
)

sample_distances_reduced <- dist(
  vst_transposed_reduced,
  method = "euclidean"
)

# 19. Perform hierarchical clustering

sample_clusters <- hclust(
  sample_distances,
  method = "ward.D2"
)

sample_clusters_reduced <- hclust(
  sample_distances_reduced,
  method = "ward.D2"
)

# 20. Visualize hierarchical clustering

plot(
  sample_clusters,
  main = "Hierarchical Clustering of All Cell Lines",
  xlab = "Cell Line",
  ylab = "Clustering Height",
  sub = "",
  hang = -1,
  cex = 0.8
)

# 21. Visualize reduced hierarchical clustering

plot(
  sample_clusters_reduced,
  main = "Hierarchical Clustering Excluding FT33 and FT246",
  xlab = "Cell Line",
  ylab = "Clustering Height",
  sub = "",
  hang = -1,
  cex = 0.8
)

# 22. Export original hierarchical clustering figure

png(
  filename = "figures/Clustering_all_cell_lines.png",
  width = 12,
  height = 7,
  units = "in",
  res = 300
)

plot(
  sample_clusters,
  main = "Hierarchical Clustering of All Cell Lines",
  xlab = "Cell Line",
  ylab = "Clustering Height",
  sub = "",
  hang = -1,
  cex = 0.8
)

dev.off()

# 23. Export reduced hierarchical clustering figure

png(
  filename = "figures/Clustering_excluding_low_depth.png",
  width = 12,
  height = 7,
  units = "in",
  res = 300
)

plot(
  sample_clusters_reduced,
  main = "Hierarchical Clustering: Reduced Dataset",
  xlab = "Cell Line",
  ylab = "Clustering Height",
  sub = "",
  hang = -1,
  cex = 0.8
)

dev.off()

# 24. Calculate gene-wise expression variance

gene_variances <- apply(vst_matrix, 1, var)

# 25. Rank genes by expression variance

ranked_genes <- sort(
  gene_variances,
  decreasing = TRUE
)

# 26. Select the 50 most variable genes

top_50_genes <- names(ranked_genes)[1:50]

# 27. Extract expression values for selected genes

heatmap_matrix <- vst_matrix[top_50_genes, ]

# 28. Calculate row-wise Z-scores

heatmap_scaled <- t(scale(t(heatmap_matrix)))

# 29. Create sample annotations for heatmap

heatmap_annotation <- data.frame(
  Group = colData(vsd)$Group
)

rownames(heatmap_annotation) <- colnames(vst_matrix)

# 30. Define biological group colors

annotation_colors <- list(
  Group = c(
    "Breast cancer" = "#F8766D",
    "Breast comparison" = "#7CAE00",
    "Gynecologic comparison" = "#00BFC4",
    "Ovarian cancer" = "#C77CFF"
  )
)

# 31. Generate clustered expression heatmap

pheatmap(
  heatmap_scaled,
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "ward.D2",
  annotation_col = heatmap_annotation,
  annotation_colors = annotation_colors,
  color = colorRampPalette(
    c("navy", "white", "firebrick3")
  )(100),
  breaks = seq(-5, 5, length.out = 101),
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 6,
  fontsize_col = 9,
  border_color = NA,
  main = "Top 50 Most Variable Genes"
)

# 32. Match selected genes to original annotations

gene_matches <- match(
  top_50_genes,
  expression_data$Geneid
)

# 33. Create annotation table for top 50 genes

top_gene_annotations <- data.frame(
  Ensembl_ID = top_50_genes,
  Gene_Symbol = expression_data$Genename[gene_matches],
  Variance = unname(ranked_genes[top_50_genes])
)

# 34. Create readable gene labels for heatmap

gene_labels <- top_gene_annotations$Gene_Symbol

# 35. Export annotated list of highly variable genes

write.csv(
  top_gene_annotations,
  file = "results/top_50_variable_genes.csv",
  row.names = FALSE
)

# 36. Define reusable heatmap color settings

heatmap_colors <- colorRampPalette(
  c("navy", "white", "firebrick3")
)(100)

heatmap_breaks <- seq(
  -3, 3, length.out = 101
)

# 37. Generate annotated heatmap with gene symbols

heatmap_full <- pheatmap(
  heatmap_scaled,
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "ward.D2",
  annotation_col = heatmap_annotation,
  annotation_colors = annotation_colors,
  color = heatmap_colors,
  breaks = heatmap_breaks,
  labels_row = gene_labels,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 10,
  border_color = NA,
  main = "Top 50 Most Variable Genes: All Cell Lines"
)

# 38. Export finalized full-dataset heatmap

png(
  filename = "figures/Heatmap_top50_all_cell_lines.png",
  width = 12,
  height = 11,
  units = "in",
  res = 300
)

grid::grid.newpage()

grid::grid.draw(heatmap_full$gtable)

dev.off()

# 39. Extract original top 50 genes from reduced dataset

heatmap_matrix_reduced <- vst_matrix_reduced[top_50_genes, ]

# 40. Standardize reduced heatmap expression values

heatmap_scaled_reduced <- t(
  scale(t(heatmap_matrix_reduced))
)

# 41. Create annotations for reduced heatmap

heatmap_annotation_reduced <- heatmap_annotation[
  colnames(heatmap_scaled_reduced),
  ,
  drop = FALSE
]

# 42. Generate reduced heatmap using original top 50 genes

heatmap_reduced <- pheatmap(
  heatmap_scaled_reduced,
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "ward.D2",
  annotation_col = heatmap_annotation_reduced,
  annotation_colors = annotation_colors,
  color = heatmap_colors,
  breaks = heatmap_breaks,
  labels_row = gene_labels,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 6,
  fontsize_col = 10,
  border_color = NA,
  main = "Original Top 50 Genes: Excluding FT33 and FT246"
)

# 43. Export reduced heatmap using original top 50 genes

png(
  filename = "figures/Heatmap_top50_fixed_reduced.png",
  width = 12,
  height = 11,
  units = "in",
  res = 300
)

grid::grid.newpage()

grid::grid.draw(heatmap_reduced$gtable)

dev.off()

# 44. Calculate gene variance in reduced dataset

gene_variances_reduced <- apply(
  vst_matrix_reduced,
  1,
  var
)

# 45. Rank reduced dataset genes by variance

ranked_genes_reduced <- sort(
  gene_variances_reduced,
  decreasing = TRUE
)

# 46. Select independently ranked top 50 genes

top_50_genes_reduced <- names(
  ranked_genes_reduced
)[1:50]

# 47. Identify shared highly variable genes

shared_genes <- intersect(
  top_50_genes,
  top_50_genes_reduced
)

# 48. Calculate percentage of original genes retained

gene_overlap_percent <- (
  length(shared_genes) / length(top_50_genes)
) * 100

# 49. Identify genes no longer ranked in the top 50

lost_genes <- setdiff(
  top_50_genes,
  top_50_genes_reduced
)

# 50. Identify genes newly ranked in the top 50

gained_genes <- setdiff(
  top_50_genes_reduced,
  top_50_genes
)

# 51. Combine unique genes from both top 50 lists

combined_genes <- union(
  top_50_genes,
  top_50_genes_reduced
)

# 52. Compare gene rankings and variances

gene_rank_comparison <- data.frame(
  Ensembl_ID = combined_genes,
  Gene_Symbol = expression_data$Genename[
    match(combined_genes, expression_data$Geneid)
  ],
  Full_Rank = match(combined_genes, names(ranked_genes)),
  Reduced_Rank = match(combined_genes, names(ranked_genes_reduced)),
  Full_Variance = unname(ranked_genes[combined_genes]),
  Reduced_Variance = unname(ranked_genes_reduced[combined_genes])
)

# 53. Calculate changes in gene rank

gene_rank_comparison$Rank_Change <-
  gene_rank_comparison$Full_Rank -
  gene_rank_comparison$Reduced_Rank

# 54. Calculate percentage change in gene variance

gene_rank_comparison$Variance_Change_Percent <-
  (
    (gene_rank_comparison$Reduced_Variance -
       gene_rank_comparison$Full_Variance) /
      gene_rank_comparison$Full_Variance
  ) * 100

# 55. Categorize genes by top 50 membership

gene_rank_comparison$Status <- "Retained"

gene_rank_comparison$Status[
  gene_rank_comparison$Ensembl_ID %in% lost_genes
] <- "Original only"

gene_rank_comparison$Status[
  gene_rank_comparison$Ensembl_ID %in% gained_genes
] <- "Reduced only"

# 56. Export gene-ranking sensitivity analysis

write.csv(
  gene_rank_comparison,
  file = "results/gene_rank_comparison.csv",
  row.names = FALSE
)

# 57. Extract independently ranked top 50 genes

heatmap_matrix_independent <-
  vst_matrix_reduced[top_50_genes_reduced, ]

# 58. Calculate Z-scores for independently selected genes

heatmap_scaled_independent <- t(
  scale(t(heatmap_matrix_independent))
)

# 59. Retrieve gene symbols for independent gene selection

gene_labels_independent <- expression_data$Genename[
  match(
    top_50_genes_reduced,
    expression_data$Geneid
  )
]

# 60. Generate independently ranked reduced heatmap

heatmap_independent <- pheatmap(
  heatmap_scaled_independent,
  scale = "none",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "ward.D2",
  annotation_col = heatmap_annotation_reduced,
  annotation_colors = annotation_colors,
  color = heatmap_colors,
  breaks = heatmap_breaks,
  labels_row = gene_labels_independent,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 6,
  fontsize_col = 10,
  border_color = NA,
  main = "Top 50 Variable Genes: Reduced Dataset"
)

# 61. Export independently ranked reduced heatmap

png(
  filename = "figures/Heatmap_top50_independent_reduced.png",
  width = 12,
  height = 11,
  units = "in",
  res = 300
)

grid::grid.newpage()

grid::grid.draw(heatmap_independent$gtable)

dev.off()