#!/usr/bin/env Rscript
# Sensitivity check: primary analysis (outlier excluded) vs analysis with all samples
suppressPackageStartupMessages(library(ggplot2))
options(bitmapType = "cairo")
args <- commandArgs(trailingOnly = TRUE)
a <- read.csv(args[1], stringsAsFactors = FALSE)
b <- read.csv(args[2], stringsAsFactors = FALSE)
padj_cut <- as.numeric(args[3]); lfc_cut <- as.numeric(args[4])

is_sig <- function(d) !is.na(d$padj) & d$padj < padj_cut & abs(d$log2FoldChange) >= lfc_cut
sa <- a$gene_id[is_sig(a)]; sb <- b$gene_id[is_sig(b)]
shared <- intersect(sa, sb)
jac <- length(shared) / length(union(sa, sb))

m <- merge(a[, c("gene_id", "gene_name", "log2FoldChange")], b[, c("gene_id", "log2FoldChange")],
           by = "gene_id", suffixes = c("_primary", "_all"))
m <- m[complete.cases(m), ]
rho <- cor(m$log2FoldChange_primary, m$log2FoldChange_all, method = "spearman")

lines <- c(
  "Sensitivity analysis: primary (outlier excluded) vs all samples",
  paste("Significant genes, primary:", length(sa)),
  paste("Significant genes, all samples:", length(sb)),
  paste("Shared:", length(shared)),
  paste("Only in primary:", length(setdiff(sa, sb))),
  paste("Only in all samples:", length(setdiff(sb, sa))),
  paste("Jaccard overlap:", round(jac, 3)),
  paste("Spearman correlation of log2FC (genes tested in both):", round(rho, 3))
)
writeLines(lines, "sensitivity_summary.txt")
cat(paste(lines, collapse = "\n"), "\n")

p <- ggplot(m, aes(log2FoldChange_primary, log2FoldChange_all)) +
  geom_point(alpha = 0.4, size = 1) + geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
  labs(title = "log2 fold change: primary vs all samples",
       x = "primary (outlier excluded)", y = "all samples") + theme_bw()
ggsave("sensitivity_lfc_scatter.png", p, width = 6, height = 6, dpi = 150)
