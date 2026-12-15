#!/usr/bin/env Rscript
# Differential expression with DESeq2: SNF2 mutant vs wild type (positive log2FC = higher in SNF2)
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
counts_file <- args[1]; meta_file <- args[2]; id <- args[3]
exclude <- args[4]; padj_cut <- as.numeric(args[5]); lfc_cut <- as.numeric(args[6])

cnt  <- read.delim(counts_file, check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)
stopifnot(!any(duplicated(cnt$gene_id)))
stopifnot(all(meta$sample %in% colnames(cnt)))

drop <- if (exclude %in% c("NONE", "")) character(0) else strsplit(exclude, ",")[[1]]
stopifnot(all(drop %in% meta$sample))
keep <- setdiff(meta$sample, drop)

mat <- as.matrix(cnt[, keep, drop = FALSE])
rownames(mat) <- cnt$gene_id
mat <- round(mat)
storage.mode(mat) <- "integer"

meta <- meta[match(keep, meta$sample), , drop = FALSE]
rownames(meta) <- meta$sample
meta$condition <- factor(meta$condition, levels = c("WT", "SNF2"))
cat("Analysis:", id, "| samples:", length(keep), "| excluded:",
    ifelse(length(drop) == 0, "none", paste(drop, collapse = ",")), "\n")
print(table(meta$condition))

dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = ~ condition)
smallest_group <- min(table(meta$condition))
dds <- dds[rowSums(counts(dds) >= 10) >= smallest_group, ]   # drop very low-count genes
cat("Genes kept after low-count filter:", nrow(dds), "\n")
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "SNF2", "WT"), alpha = padj_cut)
res_df <- as.data.frame(res)
res_df$gene_id   <- rownames(res_df)
res_df$gene_name <- cnt$gene_name[match(res_df$gene_id, cnt$gene_id)]
res_df <- res_df[order(res_df$padj, na.last = TRUE),
                 c("gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
write.csv(res_df, paste0(id, "_results.csv"), row.names = FALSE)

norm <- counts(dds, normalized = TRUE)
write.csv(data.frame(gene_id = rownames(norm), norm, check.names = FALSE),
          paste0(id, "_normalized_counts.csv"), row.names = FALSE)

vsd <- vst(dds, blind = TRUE)
write.csv(data.frame(gene_id = rownames(assay(vsd)), assay(vsd), check.names = FALSE),
          paste0(id, "_vst.csv"), row.names = FALSE)

sig  <- res_df[!is.na(res_df$padj) & res_df$padj < padj_cut & abs(res_df$log2FoldChange) >= lfc_cut, ]
snf2 <- res_df[res_df$gene_name %in% "SNF2", ]
lines <- c(
  paste("Analysis:", id),
  paste("Samples used:", length(keep), "(", paste(table(meta$condition)[["WT"]], "WT,", table(meta$condition)[["SNF2"]], "SNF2 )")),
  paste("Excluded:", ifelse(length(drop) == 0, "none", paste(drop, collapse = ","))),
  paste("Genes tested:", nrow(dds)),
  paste0("Significant (padj < ", padj_cut, " and |log2FC| >= ", lfc_cut, "): ", nrow(sig)),
  paste("  higher in SNF2:", sum(sig$log2FoldChange > 0)),
  paste("  lower in SNF2:", sum(sig$log2FoldChange < 0)),
  if (nrow(snf2) > 0) paste0("Sanity check, SNF2 gene (knockout): log2FC = ", round(snf2$log2FoldChange[1], 2),
                             ", padj = ", signif(snf2$padj[1], 3), " (expect strongly negative)")
  else "Sanity check: SNF2 gene not found in the tested genes"
)
writeLines(lines, paste0(id, "_summary.txt"))
cat(paste(lines, collapse = "\n"), "\n")
