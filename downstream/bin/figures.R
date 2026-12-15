#!/usr/bin/env Rscript
# PCA, volcano plot and heatmap of the top differentially expressed genes
suppressPackageStartupMessages({library(ggplot2); library(pheatmap); library(ggrepel)})
options(bitmapType = "cairo")
args <- commandArgs(trailingOnly = TRUE)
vst_file <- args[1]; res_file <- args[2]; meta_file <- args[3]; id <- args[4]
padj_cut <- as.numeric(args[5]); lfc_cut <- as.numeric(args[6])

vst <- read.csv(vst_file, check.names = FALSE, stringsAsFactors = FALSE)
rownames(vst) <- vst$gene_id; vst$gene_id <- NULL
res  <- read.csv(res_file, stringsAsFactors = FALSE)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)
meta <- meta[match(colnames(vst), meta$sample), ]

# --- PCA on the 500 most variable genes
top <- head(order(apply(vst, 1, var), decreasing = TRUE), 500)
pca <- prcomp(t(vst[top, ]))
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
df  <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], sample = colnames(vst), condition = meta$condition)
p1 <- ggplot(df, aes(PC1, PC2, colour = condition, label = sample)) +
  geom_point(size = 3) +
  geom_text_repel(size = 3.2, show.legend = FALSE, box.padding = 0.6, point.padding = 0.4, min.segment.length = 0, max.overlaps = Inf, seed = 1) +
  labs(title = paste("PCA -", id), x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)")) +
  theme_bw()
ggsave(paste0(id, "_pca.png"), p1, width = 7, height = 5.5, dpi = 150)

# --- Volcano plot
v <- res[!is.na(res$padj), ]
v$status <- "not significant"
v$status[v$padj < padj_cut & v$log2FoldChange >=  lfc_cut] <- "higher in SNF2"
v$status[v$padj < padj_cut & v$log2FoldChange <= -lfc_cut] <- "lower in SNF2"
v$neglog <- -log10(pmax(v$padj, 1e-300))   # padj that underflowed to 0 are plotted at 300
lab <- v[v$gene_name %in% "SNF2" | rank(v$padj, ties.method = "first") <= 10, ]
p2 <- ggplot(v, aes(log2FoldChange, neglog, colour = status)) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_text_repel(data = lab, aes(label = gene_name), size = 3.2, show.legend = FALSE, box.padding = 0.5, min.segment.length = 0, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = c("not significant" = "grey70", "higher in SNF2" = "#C0392B", "lower in SNF2" = "#2E6F9E")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", colour = "grey50") +
  labs(title = paste("Volcano plot -", id), x = "log2 fold change (SNF2 vs WT)", y = "-log10 adjusted p-value") +
  theme_bw()
ggsave(paste0(id, "_volcano.png"), p2, width = 7.5, height = 6, dpi = 150)

# --- Heatmap of the 40 most significant genes
sig <- v[v$padj < padj_cut & abs(v$log2FoldChange) >= lfc_cut, ]
topg <- head(sig$gene_id, 40)
if (length(topg) >= 2) {
  ann <- data.frame(condition = meta$condition, row.names = colnames(vst))
  pheatmap(as.matrix(vst[topg, ]), scale = "row", annotation_col = ann,
           labels_row = v$gene_name[match(topg, v$gene_id)],
           main = paste("Top significant genes -", id),
           filename = paste0(id, "_heatmap_top40.png"), width = 7, height = 9)
}
