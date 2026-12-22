#!/usr/bin/env Rscript
# GSVA score difference (High - Low) bar plot for selected pathways in
# GSE136337 (TTLL12 high vs low groups). Reproduces the local PPT-style figure:
# bars = mean(GSVA score High) - mean(GSVA score Low), error bars = 95% CI
# (mean difference +/- 1.96 * sqrt(SE_high^2 + SE_low^2)),
# stars = limma BH-adjusted P from the full 16,213-term GSVA table.
#
# Usage:
#   Rscript scripts/14_plot_gsva_pathway_barplot.R [repo_root]
#
# Outputs:
#   results/figures/gsva_ttll12_gse136337_pathway_barplot.pdf / .png

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
})

stats_file <- file.path(root, "data", "curated",
                        "gsva_ttll12_gse136337_selected_pathway_stats.tsv")
if (!file.exists(stats_file)) stop("Missing curated GSVA stats: ", stats_file)
stats <- read.delim(stats_file, check.names = FALSE, stringsAsFactors = FALSE)

stats$direction <- ifelse(stats$diff_high_minus_low >= 0, "Up", "Down")

# Build 23 display rows: one bold header row per group + pathway rows.
group_order <- unique(stats$category)
y_header <- setNames(integer(length(group_order)), group_order)
stats$y <- NA_integer_
pos <- 23L
for (g in group_order) {
  y_header[g] <- pos; pos <- pos - 1L
  idx <- which(stats$category == g)
  stats$y[idx] <- pos:(pos - length(idx) + 1L)
  pos <- pos - length(idx)
}
stats <- stats[order(stats$y), ]
stopifnot(all(!is.na(stats$y)))
boundaries <- c(18.5, 15.5, 12.5, 7.5, 4.5)

X_MIN <- -0.24
X_MAX <- 0.54
HEADER_X <- -0.62

p <- ggplot(stats) +
  geom_hline(yintercept = boundaries, colour = "grey88", linewidth = 0.4) +
  geom_rect(aes(xmin = pmin(0, diff_high_minus_low),
                xmax = pmax(0, diff_high_minus_low),
                ymin = y - 0.32, ymax = y + 0.32,
                fill = direction),
            colour = NA) +
  geom_errorbar(aes(y = y, xmin = ci95_low, xmax = ci95_high),
                width = 0.26, linewidth = 0.45, colour = "grey45",
                orientation = "y", inherit.aes = FALSE) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.5) +
  geom_text(aes(x = 0.485, y = y, label = significance),
            hjust = 0.5, vjust = 0.5, size = 4.2,
            fontface = "bold", colour = "black") +
  scale_fill_manual(values = c(Up = "#B82A3C", Down = "#3372B1"),
                    guide = "none") +
  scale_x_continuous(breaks = seq(-0.2, 0.4, by = 0.1),
                     labels = function(x) format(x, trim = TRUE)) +
  scale_y_continuous(breaks = stats$y, labels = stats$label) +
  labs(x = "GSVA score difference (High - Low)", y = NULL) +
  coord_cartesian(xlim = c(X_MIN, X_MAX), ylim = c(0.4, 23.6),
                  expand = FALSE, clip = "off") +
  theme_classic(base_size = 12) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 11, colour = "black", hjust = 1),
    axis.ticks.x = element_line(colour = "black", linewidth = 0.4),
    axis.text.x = element_text(size = 10, colour = "black"),
    axis.title.x = element_text(size = 12, margin = margin(t = 8)),
    axis.line.x = element_line(colour = "black", linewidth = 0.5),
    legend.position = "none",
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(t = 8, r = 12, b = 8, l = 150, unit = "pt")
  )

for (g in group_order) {
  p <- p + annotate("text", x = HEADER_X, y = y_header[g],
                    label = g, hjust = 0, vjust = 0.5,
                    fontface = "bold", size = 4.8, colour = "black")
}

fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(fig_dir, "gsva_ttll12_gse136337_pathway_barplot.pdf"), p,
       width = 10.72, height = 8.58, device = cairo_pdf)
ggsave(file.path(fig_dir, "gsva_ttll12_gse136337_pathway_barplot.png"), p,
       width = 10.72, height = 8.58, dpi = 300)
message("Wrote GSVA pathway bar plot.")
