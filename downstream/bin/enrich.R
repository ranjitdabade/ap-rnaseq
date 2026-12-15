#!/usr/bin/env Rscript
# GO Biological Process over-representation (clusterProfiler), up and down genes separately
suppressPackageStartupMessages({library(clusterProfiler); library(org.Sc.sgd.db); library(ggplot2)})
options(bitmapType = "cairo")
args <- commandArgs(trailingOnly = TRUE)
res_file <- args[1]; id <- args[2]; padj_cut <- as.numeric(args[3]); lfc_cut <- as.numeric(args[4])

res <- read.csv(res_file, stringsAsFactors = FALSE)
res <- res[!is.na(res$padj), ]
universe <- res$gene_id                       # background = all tested genes
sig <- res[res$padj < padj_cut & abs(res$log2FoldChange) >= lfc_cut, ]
sets <- list(up_in_SNF2   = sig$gene_id[sig$log2FoldChange > 0],
             down_in_SNF2 = sig$gene_id[sig$log2FoldChange < 0])

for (nm in names(sets)) {
  genes <- sets[[nm]]
  cat(nm, ":", length(genes), "genes\n")
  out_csv <- paste0(id, "_GO_BP_", nm, ".csv")
  ego <- NULL
  if (length(genes) >= 5) {
    ego <- tryCatch(
      enrichGO(gene = genes, universe = universe, OrgDb = org.Sc.sgd.db, keyType = "ORF",
               ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.2),
      error = function(e) { message("enrichGO failed: ", conditionMessage(e)); NULL })
  }
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    write.csv(as.data.frame(ego), out_csv, row.names = FALSE)
    p <- dotplot(ego, showCategory = 15) + ggtitle(paste(id, "-", nm))
    ggsave(paste0(id, "_GO_BP_", nm, ".png"), p, width = 8, height = 6, dpi = 150)
  } else {
    write.csv(data.frame(note = "no significant terms, or too few genes"), out_csv, row.names = FALSE)
  }
}
