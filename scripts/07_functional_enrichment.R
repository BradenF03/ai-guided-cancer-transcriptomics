# GSE114332 Functional Enrichment Analysis

# 1. Load required packages

library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggplot2)

# 2. Select retained genes with usable reference mappings

enrichment_background <- gene_annotation_audit[
  gene_annotation_audit$Passed_Filter &
    gene_annotation_audit$Mapping_Status == "Unique" &
    !is.na(gene_annotation_audit$Entrez_ID) &
    nzchar(gene_annotation_audit$Entrez_ID),
]

dim(enrichment_background)

length(unique(enrichment_background$Entrez_ID))

sum(duplicated(enrichment_background$Entrez_ID))

anyNA(enrichment_background$Entrez_ID)

# 3. Construct a nonredundant Entrez gene universe

background_entrez <- unique(
  enrichment_background$Entrez_ID
)

# 4. Rank retained genes by expression variance

ranked_gene_variances <- sort(
  gene_variances,
  decreasing = TRUE
)

ranked_gene_ids <- names(ranked_gene_variances)

# 5. Construct highly variable gene lists

top50_enrichment_ids <- head(
  ranked_gene_ids, 50
)

top100_enrichment_ids <- head(
  ranked_gene_ids, 100
)

top200_enrichment_ids <- head(
  ranked_gene_ids, 200
)

# 6. Create reusable Ensembl-to-Entrez mapping function

map_to_entrez <- function(gene_ids) {
  
  match_index <- match(
    gene_ids,
    enrichment_background$Original_Ensembl_ID
  )
  
  mapped_ids <- enrichment_background$Entrez_ID[
    match_index
  ]
  
  mapped_ids <- mapped_ids[
    !is.na(mapped_ids)
  ]
  
  mapped_ids <- unique(mapped_ids)
  
  stopifnot(
    all(mapped_ids %in% background_entrez)
  )
  
  return(mapped_ids)
}

# 7. Convert selected gene lists to Entrez identifiers

top50_entrez <- map_to_entrez(
  top50_enrichment_ids
)

top100_entrez <- map_to_entrez(
  top100_enrichment_ids
)

top200_entrez <- map_to_entrez(
  top200_enrichment_ids
)

# 8. Summarize enrichment identifier coverage

enrichment_mapping_summary <- data.frame(
  Gene_List = c(
    "Top 50",
    "Top 100",
    "Top 200",
    "Background"
  ),
  
  Original_Count = c(
    length(top50_enrichment_ids),
    length(top100_enrichment_ids),
    length(top200_enrichment_ids),
    length(ranked_gene_ids)
  ),
  
  Mapped_Count = c(
    length(top50_entrez),
    length(top100_entrez),
    length(top200_entrez),
    length(background_entrez)
  )
)

enrichment_mapping_summary$Excluded_Count <-
  enrichment_mapping_summary$Original_Count -
  enrichment_mapping_summary$Mapped_Count

enrichment_mapping_summary$Mapping_Percent <-
  (
    enrichment_mapping_summary$Mapped_Count /
      enrichment_mapping_summary$Original_Count
  ) * 100

# 9. Retrieve Gene Ontology annotations

background_go_annotations <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = background_entrez,
  columns = c("GOALL", "ONTOLOGYALL"),
  keytype = "ENTREZID"
)

# 10. Identify genes with Biological Process annotations

background_bp_annotations <- background_go_annotations[
  !is.na(background_go_annotations$GOALL) &
    !is.na(background_go_annotations$ONTOLOGYALL) &
    background_go_annotations$ONTOLOGYALL == "BP",
]

background_bp_entrez <- unique(
  background_bp_annotations$ENTREZID
)

# 11. Determine Biological Process coverage

enrichment_mapping_summary$BP_Annotated_Count <- c(
  sum(top50_entrez %in% background_bp_entrez),
  sum(top100_entrez %in% background_bp_entrez),
  sum(top200_entrez %in% background_bp_entrez),
  length(background_bp_entrez)
)

enrichment_mapping_summary$BP_Coverage_Percent <-
  (
    enrichment_mapping_summary$BP_Annotated_Count /
      enrichment_mapping_summary$Original_Count
  ) * 100

# 12. Construct BP-annotated gene lists

top50_bp_entrez <- intersect(
  top50_entrez,
  background_bp_entrez
)

top100_bp_entrez <- intersect(
  top100_entrez,
  background_bp_entrez
)

top200_bp_entrez <- intersect(
  top200_entrez,
  background_bp_entrez
)

# 13. Perform primary GO Biological Process enrichment

go_top200 <- clusterProfiler::enrichGO(
  gene = top200_bp_entrez,
  universe = background_bp_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  minGSSize = 10,
  maxGSSize = 500,
  readable = FALSE
)

# 14. Convert enrichment results into a table

go_top200_results <- as.data.frame(
  go_top200
)

# 15. Identify significant GO terms

go_top200_significant <- go_top200_results[
  which(go_top200_results$p.adjust < 0.05),
]

# 16. Extract the highest-ranked GO term

leading_go_term <- go_top200_results[
  which.min(go_top200_results$pvalue),
]

# 17. Extract hypergeometric test parameters

gene_ratio_values <- as.numeric(
  strsplit(leading_go_term$GeneRatio, "/")[[1]]
)

background_ratio_values <- as.numeric(
  strsplit(leading_go_term$BgRatio, "/")[[1]]
)

k <- gene_ratio_values[1]
n <- gene_ratio_values[2]

K <- background_ratio_values[1]
N <- background_ratio_values[2]

# 18. Manually calculate enrichment statistics

expected_overlap <- n * (K / N)

manual_fold_enrichment <- k / expected_overlap

# 19. Reproduce the hypergeometric p-value

manual_pvalue <- phyper(
  q = k - 1,
  m = K,
  n = N - K,
  k = n,
  lower.tail = FALSE
)

# 20. Reproduce multiple-testing correction

manual_adjusted_pvalues <- p.adjust(
  go_top200_results$pvalue,
  method = "BH"
)

# 21. Extract genes associated with the leading GO term

leading_go_entrez <- strsplit(
  leading_go_term$geneID,
  "/"
)[[1]]

# 22. Retrieve annotations for overlapping genes

leading_go_genes <- enrichment_background[
  match(
    leading_go_entrez,
    enrichment_background$Entrez_ID
  ),
  c(
    "Original_Ensembl_ID",
    "Original_Gene_Symbol",
    "Reference_Symbol",
    "Reference_Gene_Type",
    "Entrez_ID"
  )
]

# 23. Add expression variance and ranking information

leading_go_genes$Variance <- unname(
  ranked_gene_variances[
    leading_go_genes$Original_Ensembl_ID
  ]
)

leading_go_genes$Variance_Rank <- match(
  leading_go_genes$Original_Ensembl_ID,
  ranked_gene_ids
)

# 24. Create reusable GO enrichment function

run_bp_enrichment <- function(selected_genes) {
  
  stopifnot(
    all(selected_genes %in% background_bp_entrez),
    anyDuplicated(selected_genes) == 0
  )
  
  enrichment_result <- clusterProfiler::enrichGO(
    gene = selected_genes,
    universe = background_bp_entrez,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    minGSSize = 10,
    maxGSSize = 500,
    readable = FALSE
  )
  
  return(enrichment_result)
}

# 25. Perform gene-list size sensitivity analysis

go_top50 <- run_bp_enrichment(
  top50_bp_entrez
)

go_top100 <- run_bp_enrichment(
  top100_bp_entrez
)

go_top50_results <- as.data.frame(go_top50)

go_top100_results <- as.data.frame(go_top100)

# 26. Rank genes in the reduced dataset

ranked_gene_variances_reduced <- sort(
  gene_variances_reduced,
  decreasing = TRUE
)

ranked_gene_ids_reduced <- names(
  ranked_gene_variances_reduced
)

top200_enrichment_ids_reduced <- head(
  ranked_gene_ids_reduced,
  200
)

# 27. Compare top 200 gene selection

shared_top200_genes <- intersect(
  top200_enrichment_ids,
  top200_enrichment_ids_reduced
)

lost_top200_genes <- setdiff(
  top200_enrichment_ids,
  top200_enrichment_ids_reduced
)

gained_top200_genes <- setdiff(
  top200_enrichment_ids_reduced,
  top200_enrichment_ids
)

top200_overlap_percent <- (
  length(shared_top200_genes) /
    length(top200_enrichment_ids)
) * 100

# 28. Map reduced top 200 genes

top200_entrez_reduced <- map_to_entrez(
  top200_enrichment_ids_reduced
)

top200_bp_entrez_reduced <- intersect(
  top200_entrez_reduced,
  background_bp_entrez
)

# 29. Perform reduced dataset enrichment

go_top200_reduced <- run_bp_enrichment(
  top200_bp_entrez_reduced
)

go_top200_reduced_results <- as.data.frame(
  go_top200_reduced
)

# 30. Create enrichment summary function

summarize_enrichment <- function(
    analysis_name,
    selected_genes,
    results
) {
  
  data.frame(
    Analysis = analysis_name,
    
    BP_Annotated_Genes = length(selected_genes),
    
    Terms_Returned = nrow(results),
    
    Nominally_Significant = sum(
      results$pvalue < 0.05,
      na.rm = TRUE
    ),
    
    Adjusted_Significant = sum(
      results$p.adjust < 0.05,
      na.rm = TRUE
    ),
    
    Minimum_Pvalue = if (nrow(results) > 0) {
      min(results$pvalue, na.rm = TRUE)
    } else {
      NA_real_
    },
    
    Minimum_Adjusted_Pvalue = if (nrow(results) > 0) {
      min(results$p.adjust, na.rm = TRUE)
    } else {
      NA_real_
    }
  )
}

# 31. Summarize enrichment sensitivity analyses

enrichment_sensitivity_summary <- rbind(
  
  summarize_enrichment(
    "Full - Top 50",
    top50_bp_entrez,
    go_top50_results
  ),
  
  summarize_enrichment(
    "Full - Top 100",
    top100_bp_entrez,
    go_top100_results
  ),
  
  summarize_enrichment(
    "Full - Top 200",
    top200_bp_entrez,
    go_top200_results
  ),
  
  summarize_enrichment(
    "Reduced - Top 200",
    top200_bp_entrez_reduced,
    go_top200_reduced_results
  )
)

# 32. Compare GO term membership

shared_go_terms <- intersect(
  go_top200_results$ID,
  go_top200_reduced_results$ID
)

lost_go_terms <- setdiff(
  go_top200_results$ID,
  go_top200_reduced_results$ID
)

gained_go_terms <- setdiff(
  go_top200_reduced_results$ID,
  go_top200_results$ID
)

all_go_terms <- union(
  go_top200_results$ID,
  go_top200_reduced_results$ID
)

# 33. Calculate GO term overlap statistics

go_term_retention_percent <- (
  length(shared_go_terms) /
    nrow(go_top200_results)
) * 100

go_jaccard_similarity <- (
  length(shared_go_terms) /
    length(all_go_terms)
)

# 34. Merge full and reduced enrichment results

go_term_comparison <- merge(
  
  go_top200_results[, c(
    "ID",
    "Description",
    "FoldEnrichment",
    "pvalue",
    "p.adjust",
    "Count"
  )],
  
  go_top200_reduced_results[, c(
    "ID",
    "FoldEnrichment",
    "pvalue",
    "p.adjust",
    "Count"
  )],
  
  by = "ID",
  
  suffixes = c("_Full", "_Reduced")
)

# 35. Calculate changes in enrichment statistics

go_term_comparison$Fold_Change <-
  go_term_comparison$FoldEnrichment_Reduced /
  go_term_comparison$FoldEnrichment_Full

go_term_comparison$Count_Change <-
  go_term_comparison$Count_Reduced -
  go_term_comparison$Count_Full

# 36. Calculate enrichment correlations

go_fold_correlation <- cor(
  go_term_comparison$FoldEnrichment_Full,
  go_term_comparison$FoldEnrichment_Reduced,
  method = "spearman"
)

go_pvalue_correlation <- cor(
  go_term_comparison$pvalue_Full,
  go_term_comparison$pvalue_Reduced,
  method = "spearman"
)

# 37. Compare selected biological processes

selected_go_ids <- c(
  "GO:0048260",
  "GO:0030858",
  "GO:0045606",
  "GO:0045684",
  "GO:0001754"
)

selected_go_comparison <- go_term_comparison[
  match(
    selected_go_ids,
    go_term_comparison$ID
  ),
]

# 38. Assess retention of leading GO term genes

leading_go_genes$Reduced_Variance <- unname(
  ranked_gene_variances_reduced[
    leading_go_genes$Original_Ensembl_ID
  ]
)

leading_go_genes$Reduced_Rank <- match(
  leading_go_genes$Original_Ensembl_ID,
  ranked_gene_ids_reduced
)

leading_go_genes$Retained_Top200 <-
  leading_go_genes$Original_Ensembl_ID %in%
  top200_enrichment_ids_reduced

# 39. Prepare enrichment visualization data

go_plot_data <- head(
  go_top200_results[
    order(go_top200_results$pvalue),
  ],
  15
)

go_plot_data$Description <- factor(
  go_plot_data$Description,
  levels = rev(go_plot_data$Description)
)

go_plot_data$NegLog10_Adjusted_Pvalue <-
  -log10(go_plot_data$p.adjust)

# 40. Visualize primary GO enrichment

go_enrichment_plot <- ggplot(
  go_plot_data,
  aes(
    x = FoldEnrichment,
    y = Description
  )
) +
  geom_point(
    aes(
      size = Count,
      color = NegLog10_Adjusted_Pvalue
    )
  ) +
  scale_color_gradient(
    low = "steelblue",
    high = "firebrick",
    limits = c(0, -log10(0.05))
  ) +
  scale_size_area(
    max_size = 8,
    breaks = sort(unique(go_plot_data$Count))
  ) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "grey50"
  ) +
  expand_limits(x = 1) +
  labs(
    title = "GO Biological Process Enrichment",
    subtitle = paste(
      "Top 15 terms ranked by raw p-value",
      "- full top 200 analysis"
    ),
    x = "Fold enrichment",
    y = NULL,
    size = "Gene count",
    color = "-log10(BH-adjusted p)",
    caption = paste(
      "48 selected BP-annotated genes;",
      "6,633 background genes.",
      "No terms significant at BH-adjusted p < 0.05."
    )
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 9),
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0),
    legend.position = "right"
  )

print(go_enrichment_plot)

# 41. Save primary enrichment visualization

ggsave(
  filename = "figures/GO_BP_top200_full.png",
  plot = go_enrichment_plot,
  width = 12,
  height = 8,
  dpi = 300
)

# 42. Visualize enrichment sensitivity

go_sensitivity_plot <- ggplot(
  go_term_comparison,
  aes(
    x = FoldEnrichment_Full,
    y = FoldEnrichment_Reduced
  )
) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_point(
    color = "steelblue",
    alpha = 0.35,
    size = 2
  ) +
  geom_point(
    data = selected_go_comparison,
    color = "firebrick",
    size = 3
  ) +
  coord_equal() +
  labs(
    title = "Sensitivity of GO Biological Process Enrichment",
    subtitle = paste0(
      "Shared GO terms: ",
      nrow(go_term_comparison),
      " | Spearman rho = ",
      round(go_fold_correlation, 3)
    ),
    x = "Fold enrichment - full dataset",
    y = "Fold enrichment - reduced dataset",
    caption = paste(
      "Red points indicate the five leading terms",
      "from the primary analysis.",
      "No terms reached adjusted significance."
    )
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold"),
    plot.caption = element_text(hjust = 0)
  )

print(go_sensitivity_plot)

# 43. Save enrichment sensitivity visualization

ggsave(
  filename = "figures/GO_BP_sensitivity.png",
  plot = go_sensitivity_plot,
  width = 9,
  height = 9,
  dpi = 300
)

# 44. Export functional enrichment results

write.csv(
  enrichment_mapping_summary,
  "results/enrichment_mapping_summary.csv",
  row.names = FALSE
)

write.csv(
  enrichment_sensitivity_summary,
  "results/enrichment_sensitivity_summary.csv",
  row.names = FALSE
)

write.csv(
  go_top50_results,
  "results/GO_BP_top50_full.csv",
  row.names = FALSE
)

write.csv(
  go_top100_results,
  "results/GO_BP_top100_full.csv",
  row.names = FALSE
)

write.csv(
  go_top200_results,
  "results/GO_BP_top200_full.csv",
  row.names = FALSE
)

write.csv(
  go_top200_reduced_results,
  "results/GO_BP_top200_reduced.csv",
  row.names = FALSE
)

write.csv(
  go_term_comparison,
  "results/GO_BP_term_comparison.csv",
  row.names = FALSE
)

write.csv(
  selected_go_comparison,
  "results/GO_BP_selected_terms.csv",
  row.names = FALSE
)

write.csv(
  leading_go_genes,
  "results/GO_BP_leading_genes.csv",
  row.names = FALSE
)

# 45. Summarize enrichment robustness

enrichment_robustness <- data.frame(
  Metric = c(
    "Top 200 genes shared",
    "Top 200 gene retention percent",
    "BP-annotated genes shared",
    "GO terms shared",
    "GO terms lost",
    "GO terms gained",
    "GO term retention percent",
    "GO Jaccard similarity",
    "Fold enrichment Spearman correlation",
    "Raw p-value Spearman correlation",
    "GO terms with unchanged gene count"
  ),
  
  Value = c(
    length(shared_top200_genes),
    top200_overlap_percent,
    length(intersect(
      top200_bp_entrez,
      top200_bp_entrez_reduced
    )),
    length(shared_go_terms),
    length(lost_go_terms),
    length(gained_go_terms),
    go_term_retention_percent,
    go_jaccard_similarity,
    go_fold_correlation,
    go_pvalue_correlation,
    sum(go_term_comparison$Count_Change == 0)
  )
)

write.csv(
  enrichment_robustness,
  "results/enrichment_robustness.csv",
  row.names = FALSE
)

# 46. Export selected enrichment gene identities

enrichment_gene_lists <- rbind(
  
  data.frame(
    Analysis = "Full - Top 50",
    Entrez_ID = top50_bp_entrez
  ),
  
  data.frame(
    Analysis = "Full - Top 100",
    Entrez_ID = top100_bp_entrez
  ),
  
  data.frame(
    Analysis = "Full - Top 200",
    Entrez_ID = top200_bp_entrez
  ),
  
  data.frame(
    Analysis = "Reduced - Top 200",
    Entrez_ID = top200_bp_entrez_reduced
  )
)

write.csv(
  enrichment_gene_lists,
  "results/enrichment_selected_genes.csv",
  row.names = FALSE
)

write.csv(
  data.frame(Entrez_ID = background_bp_entrez),
  "results/enrichment_background_genes.csv",
  row.names = FALSE
)
