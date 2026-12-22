#!/usr/bin/env Rscript
# Heatmap of the 9 Mime1-selected genes in GSE39754 (CON vs MM).
# Reproduces the original pheatmap settings from expression/Heatmap.R:
#   rows = 9 selected genes in the original geneinterested order
#   scale = "row", no clustering, no column names, Group annotation on top
#   colors: blue-white-red, CON = #2878B5, MM = #C82423
#
# Usage:
#   Rscript scripts/10_heatmap_gse39754_selected_genes.R [repo_root]
#
# Outputs:
#   results/figures/gse39754_selected_genes_heatmap.pdf / .png

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(pheatmap)
  library(grid)
})

in_dir  <- file.path(root, "data", "processed")
fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

dat  <- readRDS(file.path(in_dir, "gse39754_symbol_log2.rds"))
meta <- read.delim(file.path(in_dir, "gse39754_sample_metadata.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)

genes <- c("TTLL12", "SLC24A3", "SH3BP2", "PIAS3", "NOD2",
           "KLHL20", "SUMO1", "PPA1", "BIRC3")
if (!all(genes %in% rownames(dat))) {
  stop("Missing heatmap genes: ", paste(setdiff(genes, rownames(dat)), collapse = ", "))
}
stopifnot(identical(colnames(dat), meta$sample_id))

mat <- as.matrix(dat[genes, meta$sample_id])
ann <- data.frame(Group = factor(meta$group, levels = c("CON", "MM")))
rownames(ann) <- meta$sample_id
ann_colors <- list(Group = c(CON = "#2878B5", MM = "#C82423"))

p <- pheatmap(
  mat,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  scale = "row",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  annotation_col = ann,
  annotation_colors = ann_colors,
  fontsize_row = 10,
  border_color = NA,
  silent = TRUE
)

png_file <- file.path(fig_dir, "gse39754_selected_genes_heatmap.png")
pdf_file <- file.path(fig_dir, "gse39754_selected_genes_heatmap.pdf")
png(png_file, width = 10.96, height = 2.32, units = "in", res = 300, bg = "white")
grid.draw(p$gtable)
dev.off()
cairo_pdf(pdf_file, width = 10.96, height = 2.32, bg = "white")
grid.draw(p$gtable)
dev.off()

z <- t(scale(t(mat)))
message("Heatmap genes: ", paste(genes, collapse = ", "))
message("Row z-score range: ", paste(round(range(z), 2), collapse = " to "))
message("Wrote ", png_file, " and ", pdf_file)
