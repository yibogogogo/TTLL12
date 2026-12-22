#!/usr/bin/env Rscript
# Volcano plot for GSE39754: MM (n = 170) vs healthy donor (n = 6).
# Thresholds: |logFC| > 1 and adj.P.Val < 0.05. TTLL12 is highlighted.
#
# Usage:
#   Rscript scripts/03_volcano_gse39754.R [repo_root]
#
# Outputs: results/figures/gse39754_volcano.{pdf,png}

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
})

tab_dir <- file.path(root, "results", "tables")
fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

res <- read.delim(file.path(tab_dir, "gse39754_limma_full.tsv.gz"),
                  check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("gene", "logFC", "adj.P.Val") %in% names(res)))

LFC_CUT <- 1
FDR_CUT <- 0.05

df <- res %>%
  mutate(
    neg_log10_fdr = -log10(adj.P.Val),
    status = case_when(
      logFC >  LFC_CUT & adj.P.Val < FDR_CUT ~ "Up",
      logFC < -LFC_CUT & adj.P.Val < FDR_CUT ~ "Down",
      TRUE ~ "Not significant"
    ),
    status = factor(status, levels = c("Up", "Down", "Not significant")),
    is_ttll12 = gene == "TTLL12"
  )

n_up   <- sum(df$status == "Up")
n_down <- sum(df$status == "Down")
tt <- df %>% filter(is_ttll12)
if (nrow(tt) != 1) stop("TTLL12 should be present exactly once.")

legend_labels <- c(
  Up = sprintf("Up (n = %d)", n_up),
  Down = sprintf("Down (n = %d)", n_down),
  `Not significant` = "Not significant"
)

p <- ggplot(df, aes(x = logFC, y = neg_log10_fdr, colour = status)) +
  geom_point(alpha = 0.45, size = 1.2) +
  scale_colour_manual(
    values = c(Up = "#C82423", Down = "#2878B5", `Not significant` = "grey80"),
    labels = legend_labels, drop = FALSE, name = NULL
  ) +
  geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed",
             colour = "grey55", linewidth = 0.4) +
  geom_hline(yintercept = -log10(FDR_CUT), linetype = "dashed",
             colour = "grey55", linewidth = 0.4) +
  geom_point(data = tt, colour = "#F5A623", size = 3.2, shape = 18) +
  geom_text_repel(
    data = tt, aes(label = gene),
    colour = "black", fontface = "bold", size = 4.5,
    box.padding = 0.6, point.padding = 0.3, min.segment.length = 0,
    segment.colour = "black", segment.size = 0.4, force = 5
  ) +
  labs(
    x = expression(Log[2] ~ fold ~ change),
    y = expression(-Log[10] ~ adjusted ~ P),
    title = "Differential expression in GSE39754",
    subtitle = "MM (n = 170) vs healthy donor (n = 6)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10),
    legend.position = "right",
    legend.text = element_text(size = 9),
    legend.background = element_blank(),
    panel.grid = element_blank()
  ) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.5)))

ggsave(file.path(fig_dir, "gse39754_volcano.pdf"), p, width = 6.8, height = 5.8)
ggsave(file.path(fig_dir, "gse39754_volcano.png"), p, width = 6.8, height = 5.8,
       dpi = 300)

message("Volcano: ", n_up, " up, ", n_down, " down (|logFC| > 1, adj.P.Val < 0.05)")
message("TTLL12: logFC = ", signif(tt$logFC, 4),
        ", -log10(adj.P.Val) = ", signif(tt$neg_log10_fdr, 4))
