#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

dir.create("results/enrichment", recursive = TRUE, showWarnings = FALSE)

res_df <- read.csv("results/deseq2/deseq2_ZNF536_KI_vs_WT.csv", stringsAsFactors = FALSE)
res_clean <- na.omit(res_df)

up_genes <- res_clean$gene[res_clean$padj < 0.05 & res_clean$log2FoldChange > 1]
down_genes <- res_clean$gene[res_clean$padj < 0.05 & res_clean$log2FoldChange < -1]
universe_genes <- res_clean$gene

cat("Upregulated DEGs:", length(up_genes), "| Downregulated DEGs:", length(down_genes), "\n")

# 1. Separate GO BP for Up and Down
ego_up <- enrichGO(gene = up_genes, universe = universe_genes, OrgDb = org.Hs.eg.db,
                   keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH",
                   pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)

ego_down <- enrichGO(gene = down_genes, universe = universe_genes, OrgDb = org.Hs.eg.db,
                     keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH",
                     pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)

write.csv(as.data.frame(ego_up), "results/enrichment/go_bp_upregulated.csv", row.names = FALSE)
write.csv(as.data.frame(ego_down), "results/enrichment/go_bp_downregulated.csv", row.names = FALSE)

if (nrow(as.data.frame(ego_up)) > 0) {
  ggsave("results/enrichment/go_bp_up_dotplot.png",
         dotplot(ego_up, showCategory = 15) + ggtitle("GO BP: Upregulated in ZNF536_KI"),
         width = 8, height = 6, dpi = 300)
  cat("\nTop Upregulated GO BP terms:\n")
  print(head(as.data.frame(ego_up)[, c("Description", "GeneRatio", "p.adjust")], 8))
}

if (nrow(as.data.frame(ego_down)) > 0) {
  ggsave("results/enrichment/go_bp_down_dotplot.png",
         dotplot(ego_down, showCategory = 15) + ggtitle("GO BP: Downregulated in ZNF536_KI"),
         width = 8, height = 6, dpi = 300)
  cat("\nTop Downregulated GO BP terms:\n")
  print(head(as.data.frame(ego_down)[, c("Description", "GeneRatio", "p.adjust")], 8))
}

# 2. Ranked GSEA across all expressed genes (using DESeq2 stat)
gene_list <- res_clean$stat
names(gene_list) <- res_clean$gene
gene_list <- sort(gene_list, decreasing = TRUE)
gene_list <- gene_list[!duplicated(names(gene_list))]

gsea_bp <- gseGO(geneList = gene_list, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                 ont = "BP", minGSSize = 15, maxGSSize = 500,
                 pvalueCutoff = 0.05, verbose = FALSE)

write.csv(as.data.frame(gsea_bp), "results/enrichment/gsea_bp_ZNF536_KI_vs_WT.csv", row.names = FALSE)

if (nrow(as.data.frame(gsea_bp)) > 0) {
  ggsave("results/enrichment/gsea_bp_dotplot.png",
         dotplot(gsea_bp, showCategory = 15, split = ".sign") + facet_grid(.~.sign) +
         ggtitle("GSEA GO BP: ZNF536_KI vs WT"),
         width = 10, height = 7, dpi = 300)
  cat("\nTop GSEA GO BP terms:\n")
  print(head(as.data.frame(gsea_bp)[, c("Description", "NES", "p.adjust")], 10))
}
