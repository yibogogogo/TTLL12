#!/usr/bin/env Rscript
# Baseline paired-WBM immune figures (GSE136337 CD138+ groups vs GSE136324 WBM).
# Three single figures:
#   immune_baseline_cibersort.png/pdf  (22 LM22 cell types, Wilcoxon/BH)
#   immune_baseline_ssgsea29.png/pdf   (29 signatures, limma/BH)
#   immune_baseline_marker28.png/pdf   (28 cell-type marker mean z-score, exploratory)
# No group difference reaches BH-FDR < 0.05 in any analysis.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages(library(ggplot2))

cur <- file.path(root, "data", "curated")
fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

to_long <- function(scores, stat_tab, label_col, p_col, order_cells = NULL) {
  id_cols <- c("patient_id", "BM_geo_accession", "TTLL12_group")
  value_cols <- setdiff(colnames(scores), id_cols)
  if (!is.null(order_cells)) value_cols <- order_cells[order_cells %in% value_cols]
  do.call(rbind, lapply(value_cols, function(cc) {
    data.frame(cell = cc, group = scores$TTLL12_group,
               score = scores[[cc]], stringsAsFactors = FALSE)
  }))
}

draw_figure <- function(long, stat_tab, label_col, p_col, ylab, title, outfile,
                        ncol = 5, width = 15, height = 10) {
  long$group <- factor(long$group, levels = c("Low", "High"))
  long$cell <- factor(long$cell, levels = rev(stat_tab[[label_col]]))
  top_p <- min(stat_tab[[p_col]])
  top_label <- stat_tab[[label_col]][which.min(stat_tab[[p_col]])]
  sub <- sprintf("Baseline paired WBM: n=326 (Low 204, High 122). No category has BH-FDR < 0.05 (top nominal p=%.3g, %s).",
                 top_p, top_label)
  p <- ggplot(long, aes(x = group, y = score, fill = group)) +
    geom_violin(scale = "width", trim = TRUE, colour = NA, alpha = 0.55,
                width = 0.75) +
    geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.9,
                 colour = "black", linewidth = 0.25) +
    facet_wrap(as.formula(paste0("~", "cell")), scales = "free_y",
               ncol = ncol) +
    scale_fill_manual(values = c(Low = "#377EB8", High = "#E41A1C")) +
    labs(x = NULL, y = ylab, title = title, subtitle = sub, fill = NULL) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y = element_text(size = 8),
      strip.text = element_text(size = 8),
      legend.position = "top",
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5),
      panel.grid.minor = element_blank()
    )
  ggsave(paste0(outfile, ".png"), p, width = width, height = height,
         dpi = 300)
  ggsave(paste0(outfile, ".pdf"), p, width = width, height = height,
         device = cairo_pdf)
}

# CIBERSORT
cib <- read.delim(file.path(cur, "immune_baseline_cibersort_scores.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
cib_stats <- read.delim(file.path(cur, "immune_baseline_cibersort_stats.tsv"),
                        check.names = FALSE, stringsAsFactors = FALSE)
long_cib <- to_long(cib, cib_stats, "cell", "wilcox_p", cib_stats$cell)
draw_figure(long_cib, cib_stats, "cell", "wilcox_p",
            "Immune Cell Relative Proportion",
            "CIBERSORT LM22: baseline paired WBM",
            file.path(fig_dir, "immune_baseline_cibersort"),
            ncol = 5, width = 15, height = 10)

# ssGSEA 29 signatures
ss <- read.delim(file.path(cur, "immune_baseline_ssgsea29_scores.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
ss_stats <- read.delim(file.path(cur, "immune_baseline_ssgsea29_stats.tsv"),
                       check.names = FALSE, stringsAsFactors = FALSE)
long_ss <- to_long(ss, ss_stats, "signature", "P.Value", ss_stats$signature)
draw_figure(long_ss, ss_stats, "signature", "P.Value",
            "ssGSEA Enrichment Score",
            "ssGSEA immune signatures: baseline paired WBM",
            file.path(fig_dir, "immune_baseline_ssgsea29"),
            ncol = 6, width = 16, height = 10)

# 28-cell-type marker mean z-scores (exploratory)
mk <- read.delim(file.path(cur, "immune_baseline_marker28_scores.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
mk_stats <- read.delim(file.path(cur, "immune_baseline_marker28_stats.tsv"),
                       check.names = FALSE, stringsAsFactors = FALSE)
long_mk <- to_long(mk, mk_stats, "cell", "wilcox_p", mk_stats$cell)
draw_figure(long_mk, mk_stats, "cell", "wilcox_p",
            "Mean marker z-score (exploratory)",
            "Cell-type marker score: baseline paired WBM",
            file.path(fig_dir, "immune_baseline_marker28"),
            ncol = 6, width = 16, height = 10)

message("Wrote baseline immune figures (CIBERSORT, ssGSEA29, marker28).")
