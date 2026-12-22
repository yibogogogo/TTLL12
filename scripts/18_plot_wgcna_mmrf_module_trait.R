#!/usr/bin/env Rscript
# Module-trait relationships heatmap for the 63 MMRF-COMPASS WGCNA modules.
# Exports the legacy version (positional trait pairing, reproducing the
# original figure) and the sample-ID-aligned corrected version.
#
# Outputs:
#   results/figures/wgcna_mmrf_module_trait_legacy.pdf / .png
#   results/figures/wgcna_mmrf_module_trait_corrected.pdf / .png

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(WGCNA)
})

cur <- file.path(root, "data", "curated")
me <- read.delim(file.path(cur, "wgcna_mmrf_module_eigengenes.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
traits <- read.delim(file.path(cur, "wgcna_mmrf_traits.tsv"),
                     check.names = FALSE, stringsAsFactors = FALSE)
ME_mat <- as.matrix(me[, -1, drop = FALSE])
rownames(ME_mat) <- me$sample_id
nSamples <- nrow(ME_mat)

fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
myColors <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(200)

draw_heatmap <- function(cor_mat, out_base, main) {
  p_mat <- corPvalueStudent(cor_mat, nSamples)
  text_mat <- paste(signif(cor_mat, 2), "\n(",
                    signif(p_mat, 1), ")", sep = "")
  dim(text_mat) <- dim(cor_mat)
  draw <- function() {
    par(mar = c(5.5, 10, 3, 2))
    labeledHeatmap(
      Matrix = cor_mat,
      xLabels = c("Iss.Stage", "OS.time"),
      yLabels = rownames(cor_mat),
      ySymbols = rownames(cor_mat),
      colorLabels = FALSE,
      colors = myColors,
      textMatrix = text_mat,
      setStdMargins = FALSE,
      cex.text = 0.35,
      main = main
    )
  }
  png(paste0(out_base, ".png"), width = 6.5, height = 12.5, units = "in",
      res = 300, bg = "white")
  draw(); dev.off()
  pdf(paste0(out_base, ".pdf"), width = 6.5, height = 12.5, bg = "white")
  draw(); dev.off()
}

# Legacy: traits in their original row order, paired positionally.
trait_legacy <- as.matrix(traits[, c("iss_stage_numeric_filled", "OS.time")])
cor_legacy <- cor(ME_mat, trait_legacy, use = "p", method = "spearman")
draw_heatmap(cor_legacy,
             file.path(fig_dir, "wgcna_mmrf_module_trait_legacy"),
             "Module-trait relationships")

# Corrected: join traits to ME rows by sample_id.
tr <- traits[match(rownames(ME_mat), traits$sample_id), ]
trait_aligned <- as.matrix(tr[, c("iss_stage_numeric_filled", "OS.time")])
cor_aligned <- cor(ME_mat, trait_aligned, use = "p", method = "spearman")
draw_heatmap(cor_aligned,
             file.path(fig_dir, "wgcna_mmrf_module_trait_corrected"),
             "Module-trait relationships")

message("Module-trait heatmaps written (63 modules; legacy + corrected).")
