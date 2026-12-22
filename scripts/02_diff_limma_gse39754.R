#!/usr/bin/env Rscript
# Differential expression of GSE39754: MM vs healthy donor (CON).
#
# Usage:
#   Rscript scripts/02_diff_limma_gse39754.R [repo_root]
#
# Outputs (results/tables/):
#   - gse39754_limma_full.tsv.gz              all tested genes
#   - gse39754_limma_adjp005.tsv.gz           adj.P.Val < 0.05
#   - gse39754_limma_adjp005_lfc1.tsv.gz      adj.P.Val < 0.05 and |logFC| > 1
#   - gse39754_ttll12_stats.tsv               TTLL12 result row
#
# Note: topTable() was used without p/lfc filters so that the exported tables
# are explicit and reproducible; original script filtered with p.value = 0.05
# (raw P) and lfc = 2 in a separate branch. Here the main significance
# criterion is BH-adjusted P < 0.05, and the volcano threshold is |logFC| > 1.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(limma)
})

in_dir  <- file.path(root, "data", "processed")
out_dir <- file.path(root, "results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat  <- readRDS(file.path(in_dir, "gse39754_symbol_log2.rds"))
meta <- read.delim(file.path(in_dir, "gse39754_sample_metadata.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(colnames(dat), meta$sample_id))

meta$group <- factor(meta$group, levels = c("CON", "MM"))
table(meta$group)

# design ~ group; coefficient "groupMM" (MM vs CON)
design <- model.matrix(~ group, data = meta)
fit <- lmFit(dat, design)
fit <- eBayes(fit)
tt <- topTable(fit, adjust = "BH", coef = "groupMM", number = Inf, sort.by = "P")

tt$gene <- rownames(tt)
tt <- tt[, c("gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]

write_gz <- function(df, path) {
  con <- gzfile(path, "wt")
  on.exit(close(con), add = TRUE)
  write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE)
}

write_gz(tt, file.path(out_dir, "gse39754_limma_full.tsv.gz"))

sig <- tt[tt$adj.P.Val < 0.05, ]
write_gz(sig, file.path(out_dir, "gse39754_limma_adjp005.tsv.gz"))

sig_lfc1 <- sig[abs(sig$logFC) > 1, ]
write_gz(sig_lfc1, file.path(out_dir, "gse39754_limma_adjp005_lfc1.tsv.gz"))

ttll12 <- tt[tt$gene == "TTLL12", ]
if (nrow(ttll12) != 1) stop("TTLL12 row not found or duplicated.")
write.table(ttll12, file.path(out_dir, "gse39754_ttll12_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("Tested genes: ", nrow(tt))
message("adj.P.Val < 0.05: ", nrow(sig),
        " (up ", sum(sig$logFC > 0), ", down ", sum(sig$logFC < 0), ")")
message("adj.P.Val < 0.05 & |logFC| > 1: ", nrow(sig_lfc1),
        " (up ", sum(sig_lfc1$logFC > 0), ", down ", sum(sig_lfc1$logFC < 0), ")")
message("TTLL12: logFC = ", signif(ttll12$logFC, 4),
        ", adj.P.Val = ", signif(ttll12$adj.P.Val, 3))
