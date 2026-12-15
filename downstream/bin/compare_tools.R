#!/usr/bin/env Rscript
# Salmon vs kallisto: compare the DESeq2 results (primary analysis) and the GO enrichment results
suppressPackageStartupMessages({library(ggplot2); library(ggrepel)})
options(bitmapType = "cairo")
args <- commandArgs(trailingOnly = TRUE)
sd <- args[1]; kd <- args[2]; padj_cut <- as.numeric(args[3]); lfc_cut <- as.numeric(args[4])

rd <- function(f) read.csv(f, stringsAsFactors = FALSE)
s <- rd(file.path(sd, "primary_results.csv")); k <- rd(file.path(kd, "primary_results.csv"))
is_sig <- function(d) !is.na(d$padj) & d$padj < padj_cut & abs(d$log2FoldChange) >= lfc_cut

sig_s <- s$gene_id[is_sig(s)]; sig_k <- k$gene_id[is_sig(k)]
shared <- intersect(sig_s, sig_k)
jac <- length(shared) / length(union(sig_s, sig_k))

m <- merge(s[, c("gene_id", "gene_name", "baseMean", "log2FoldChange", "padj")],
           k[, c("gene_id", "baseMean", "log2FoldChange", "padj")],
           by = "gene_id", suffixes = c("_salmon", "_kallisto"))
m_ok <- m[!is.na(m$log2FoldChange_salmon) & !is.na(m$log2FoldChange_kallisto), ]
rho <- cor(m_ok$log2FoldChange_salmon, m_ok$log2FoldChange_kallisto, method = "spearman")
r   <- cor(m_ok$log2FoldChange_salmon, m_ok$log2FoldChange_kallisto, method = "pearson")

# restrict to genes tested by both tools
both_ids <- m$gene_id
sig_s_b <- intersect(sig_s, both_ids); sig_k_b <- intersect(sig_k, both_ids)
jac_b <- length(intersect(sig_s_b, sig_k_b)) / length(union(sig_s_b, sig_k_b))
dir_agree <- mean(sign(m_ok$log2FoldChange_salmon[m_ok$gene_id %in% shared]) ==
                  sign(m_ok$log2FoldChange_kallisto[m_ok$gene_id %in% shared]))

# genes significant in only one tool: tested in the other tool or not?
only_s <- setdiff(sig_s, sig_k); only_k <- setdiff(sig_k, sig_s)

# key genes
key <- c("YOR290C", "YDR365W-A", "YAR010C", "YOL103W-A", "YOR142W-A", "YNL284C-A", "YOR192C-A")
kt <- m[m$gene_id %in% key, c("gene_id", "gene_name", "baseMean_salmon", "log2FoldChange_salmon", "padj_salmon",
                              "baseMean_kallisto", "log2FoldChange_kallisto", "padj_kallisto")]
write.csv(kt, "tools_key_genes.csv", row.names = FALSE)

# biggest disagreements in log2FC among genes with reasonable expression
m_ok$lfc_diff <- m_ok$log2FoldChange_kallisto - m_ok$log2FoldChange_salmon
big <- m_ok[m_ok$baseMean_salmon >= 10 & m_ok$baseMean_kallisto >= 10, ]
big <- head(big[order(-abs(big$lfc_diff)), ], 25)
write.csv(big, "tools_top_disagreements.csv", row.names = FALSE)

# GO enrichment overlap
goset <- function(f) {
  if (!file.exists(f)) return(data.frame(ID = character(), Description = character(), p.adjust = numeric()))
  d <- rd(f); if (!"ID" %in% names(d)) return(data.frame(ID = character(), Description = character(), p.adjust = numeric()))
  d[d$p.adjust < 0.05, c("ID", "Description", "p.adjust")]
}
go_lines <- c(); go_all <- list()
for (dir_name in c("up_in_SNF2", "down_in_SNF2")) {
  gs <- goset(file.path(sd, paste0("primary_GO_BP_", dir_name, ".csv")))
  gk <- goset(file.path(kd, paste0("primary_GO_BP_", dir_name, ".csv")))
  jg <- if (length(union(gs$ID, gk$ID)) > 0) length(intersect(gs$ID, gk$ID)) / length(union(gs$ID, gk$ID)) else NA
  go_lines <- c(go_lines, sprintf("GO %s: Salmon %d terms, kallisto %d terms, shared %d, Jaccard %s",
                                  dir_name, nrow(gs), nrow(gk), length(intersect(gs$ID, gk$ID)), ifelse(is.na(jg), "NA", round(jg, 3))))
  u <- union(gs$ID, gk$ID)
  if (length(u) > 0) {
    desc <- c(setNames(gs$Description, gs$ID), setNames(gk$Description, gk$ID))
    go_all[[dir_name]] <- data.frame(direction = dir_name, ID = u, Description = desc[u],
                                     in_salmon = u %in% gs$ID, in_kallisto = u %in% gk$ID,
                                     padj_salmon = gs$p.adjust[match(u, gs$ID)], padj_kallisto = gk$p.adjust[match(u, gk$ID)])
  }
}
if (length(go_all) > 0) write.csv(do.call(rbind, go_all), "tools_GO_overlap.csv", row.names = FALSE)

lines <- c(
  "Salmon vs kallisto: DESeq2 results, primary analysis (SNF2_REP6 excluded)",
  sprintf("Genes tested: Salmon %d, kallisto %d, in both %d", nrow(s), nrow(k), nrow(m)),
  sprintf("Significant genes (adj. p < %s, |log2FC| >= %s): Salmon %d, kallisto %d", padj_cut, lfc_cut, length(sig_s), length(sig_k)),
  sprintf("Shared: %d | only Salmon: %d | only kallisto: %d | Jaccard: %.3f", length(shared), length(only_s), length(only_k), jac),
  sprintf("Jaccard using only genes tested by both tools: %.3f", jac_b),
  sprintf("Of the %d only-Salmon genes, %d were not tested by kallisto; of the %d only-kallisto genes, %d were not tested by Salmon",
          length(only_s), sum(!only_s %in% k$gene_id), length(only_k), sum(!only_k %in% s$gene_id)),
  sprintf("Direction of change agrees for %.1f%% of shared significant genes", 100 * dir_agree),
  sprintf("log2FC correlation (genes tested by both): Spearman %.3f, Pearson %.3f", rho, r),
  go_lines
)
writeLines(lines, "tools_summary.txt"); cat(paste(lines, collapse = "\n"), "\n")

lab <- m_ok[m_ok$gene_id %in% key, ]
p <- ggplot(m_ok, aes(log2FoldChange_salmon, log2FoldChange_kallisto)) +
  geom_point(alpha = 0.35, size = 1) +
  geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") +
  geom_point(data = lab, colour = "#C0392B", size = 2) +
  geom_text_repel(data = lab, aes(label = gene_name), size = 3, min.segment.length = 0, max.overlaps = Inf, seed = 1) +
  labs(title = "log2 fold change: Salmon vs kallisto (SNF2 vs WT)", x = "Salmon", y = "kallisto") + theme_bw()
ggsave("tools_lfc_scatter.png", p, width = 6.5, height = 6.5, dpi = 150)
