#!/usr/bin/env Rscript
# WGCNA TOM heatmap for MMRF-COMPASS (859 expression samples; 700 selected genes).
# Uses curated TOM plot inputs computed from the final 63-module network
# (power = 4, set.seed(10), select 700 genes, plotDiss = selectTOM^7).
#
# Outputs:
#   results/figures/wgcna_mmrf_tom_heatmap.pdf / .png

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(WGCNA)
  library(gplots)
})

tom_file <- file.path(root, "data", "curated", "wgcna_mmrf_tomplot_inputs.rds")
if (!file.exists(tom_file)) stop("Missing curated TOM inputs: ", tom_file)
tom <- readRDS(tom_file)

fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
pdf_file <- file.path(fig_dir, "wgcna_mmrf_tom_heatmap.pdf")
png_file <- file.path(fig_dir, "wgcna_mmrf_tom_heatmap.png")

myheatcol <- colorpanel(250, "red", "orange", "lemonchiffon")
draw_tom <- function() {
  TOMplot(tom$plotDiss, tom$selectTree, tom$selectColors,
          main = "Network heatmap plot, selected genes", col = myheatcol)
}

png(png_file, width = 8.5, height = 8.5, units = "in", res = 300, bg = "white")
draw_tom()
dev.off()
pdf(pdf_file, width = 8.5, height = 8.5, bg = "white")
draw_tom()
dev.off()

message("Wrote TOM heatmap figures. Selected genes: ", length(tom$selectGenes),
        "; TOM power: ", tom$power, "; seed: ", tom$seed)
