#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})

dir.create("results/deseq2", recursive = TRUE, showWarnings = FALSE)

# 1. Load sample metadata and tx2gene mapping
samples <- read.csv("data/samples.csv", stringsAsFactors = FALSE)
samples$condition <- factor(samples$condition, levels = c("WT", "ZNF536_KI"))

files <- file.path("results", "quants", samples$sample, "quant.sf")
names(files) <- samples$sample
stopifnot(all(file.exists(files)))

tx2gene <- read.csv("reference/tx2gene.csv", stringsAsFactors = FALSE)

# 2. Import Salmon counts and summarize to gene level
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = FALSE)

# 3. Run DESeq2 (ZNF536_KI vs WT)
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "ZNF536_KI", "WT"))
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df <- res_df[order(res_df$padj), ]

write.csv(res_df, "results/deseq2/deseq2_ZNF536_KI_vs_WT.csv", row.names = FALSE)

# 4. Variance-stabilized transformation for PCA and Heatmap
vsd <- vst(dds, blind = FALSE)

# PCA Plot
pca_plot <- plotPCA(vsd, intgroup = "condition") +
  theme_bw() +
  ggtitle("PCA: ZNF536_KI vs WT (SH-SY5Y)")
ggsave("results/deseq2/pca_plot.png", pca_plot, width = 6, height = 5, dpi = 300)

# Volcano Plot
volcano_df <- na.omit(res_df)
volcano_df$sig <- ifelse(volcano_df$padj < 0.05 & abs(volcano_df$log2FoldChange) > 1, "Significant", "NS")

volcano_plot <- ggplot(volcano_df, aes(x = log2FoldChange, y = -log10(padj), color = sig)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("NS" = "grey60", "Significant" = "firebrick")) +
  theme_bw() +
  ggtitle("Volcano Plot: ZNF536_KI vs WT")
ggsave("results/deseq2/volcano_plot.png", volcano_plot, width = 6, height = 5, dpi = 300)

# Top 25 DEGs Heatmap
top_genes <- head(na.omit(res_df)$gene, 25)
mat <- assay(vsd)[top_genes, ]
mat <- t(scale(t(mat)))
anno <- data.frame(Condition = samples$condition, row.names = samples$sample)

png("results/deseq2/top25_heatmap.png", width = 7, height = 8, units = "in", res = 300)
pheatmap(mat, annotation_col = anno, main = "Top 25 DEGs: ZNF536_KI vs WT")
dev.off()

cat("DESeq2 complete! Top 10 genes:\n")
print(head(res_df[, c("gene", "baseMean", "log2FoldChange", "padj")], 10))
