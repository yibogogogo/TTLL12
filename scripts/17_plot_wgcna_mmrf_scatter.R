#!/usr/bin/env Rscript
# Module membership vs gene significance scatter plots for the MMRF blue module.
# Two trait panels are drawn separately (Iss Stage; OS time), and two versions
# are exported:
#   - legacy: trait vectors paired positionally in the original cli row order
#             (this reproduces the legacy figure; trait order != datExpr order)
#   - corrected: traits joined to expression rows by sample_id
#
# Outputs (each PDF + PNG):
#   results/figures/wgcna_mmrf_mm_gs_iss_legacy.*
#   results/figures/wgcna_mmrf_mm_gs_os_legacy.*
#   results/figures/wgcna_mmrf_mm_gs_iss_corrected.*
#   results/figures/wgcna_mmrf_mm_gs_os_corrected.*

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

stats_file <- file.path(root, "data", "curated", "wgcna_mmrf_blue_gene_stats.tsv")
if (!file.exists(stats_file)) stop("Missing curated blue-module stats: ", stats_file)
d <- read.delim(stats_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(d) == 725L, "TTLL12" %in% d$gene)

fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

draw_panel <- function(y_col, ylab, out_base) {
  x <- abs(d$mm_blue)
  y <- abs(d[[y_col]])
  ct <- cor.test(x, y)
  title <- sprintf("Module membership vs. gene significance\ncor=%.2f, p=%.2g",
                   ct$estimate, ct$p.value)
  ok <- d$gene == "TTLL12"
  px <- abs(d$mm_blue[ok]); py <- abs(d[[y_col]][ok])

  draw <- function() {
    par(mar = c(5, 5, 4.5, 1.5), mgp = c(3.2, 0.8, 0), cex.axis = 1.1)
    plot(x, y, pch = 1, cex = 0.65, col = "blue", bty = "o",
         xlab = "Module Membership in blue module", ylab = ylab,
         main = title, cex.main = 1.15, cex.lab = 1.15,
         cex.axis = 1.1, lwd = 1)
    points(px, py, col = "red", pch = 19, cex = 1.4)
    text(px, py, labels = "TTLL12", pos = 4, cex = 0.8, col = "red")
  }
  png(paste0(out_base, ".png"), width = 5.5, height = 5.2, units = "in",
      res = 300, bg = "white")
  draw(); dev.off()
  pdf(paste0(out_base, ".pdf"), width = 5.5, height = 5.2, bg = "white")
  draw(); dev.off()
  message(basename(out_base), ": cor=", round(ct$estimate, 4),
          ", p=", signif(ct$p.value, 3),
          "; TTLL12 x=", round(px, 4), ", y=", round(py, 4))
}

draw_panel("gs_iss_legacy", "Gene significance for Iss Stage",
           file.path(fig_dir, "wgcna_mmrf_mm_gs_iss_legacy"))
draw_panel("gs_os_legacy", "Gene significance for OS time",
           file.path(fig_dir, "wgcna_mmrf_mm_gs_os_legacy"))
draw_panel("gs_iss_aligned", "Gene significance for Iss Stage",
           file.path(fig_dir, "wgcna_mmrf_mm_gs_iss_corrected"))
draw_panel("gs_os_aligned", "Gene significance for OS time",
           file.path(fig_dir, "wgcna_mmrf_mm_gs_os_corrected"))
