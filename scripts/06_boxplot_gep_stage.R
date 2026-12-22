#!/usr/bin/env Rscript
# TTLL12 expression across GEP disease stages: HD, MGUS, SMM, MM.
# The MM group is the 414-sample "MM (MY removed)" set from 04_prepare_gep.R.
# Welch two-sample t-test vs MM per group; significance stars use the
# cutpoints of the original analysis.
#
# Usage:
#   Rscript scripts/06_boxplot_gep_stage.R [repo_root]
#
# Outputs:
#   results/figures/ttll12_boxplot_gep_stage.pdf / .png
#   results/tables/ttll12_gep_stage_stats.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
})

in_dir  <- file.path(root, "data", "processed")
fig_dir <- file.path(root, "results", "figures")
tab_dir <- file.path(root, "results", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

gep <- read.delim(file.path(root, "data", "curated", "gep_ttll12_expression.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
if (!"ttll12_log2" %in% names(gep)) stop("Missing ttll12_log2 column in curated GEP data.")
levels_stage <- c("HD", "MGUS", "SMM", "MM")
if (!all(levels_stage %in% gep$group)) stop("Missing GEP disease-stage groups.")
df <- gep[gep$group %in% levels_stage, ]
df$group <- factor(df$group, levels = levels_stage)
df$expression <- df$ttll12_log2
stopifnot(identical(as.integer(table(df$group)), c(22L, 44L, 12L, 414L)))

symnum_original <- function(p) {
  if (p < 1e-4) "****" else if (p < 1e-3) "***" else
    if (p < 1e-2) "**" else if (p < 0.05) "*" else "ns"
}

comps <- list(
  list(i = 1, j = 4, a = "HD",   b = "MM"),  # HD vs MM
  list(i = 2, j = 4, a = "MGUS", b = "MM"),  # MGUS vs MM
  list(i = 3, j = 4, a = "SMM",  b = "MM")   # SMM vs MM
)
stats <- do.call(rbind, lapply(comps, function(cmp) {
  x <- df$expression[df$group == cmp$a]
  y <- df$expression[df$group == cmp$b]
  tt <- t.test(x, y)
  data.frame(
    panel = "GEP",
    comparison = paste0(cmp$b, " vs ", cmp$a),
    group_1 = cmp$a, group_2 = cmp$b,
    n_1 = length(x), n_2 = length(y),
    median_1 = median(x), median_2 = median(y),
    mean_1 = mean(x), mean_2 = mean(y),
    test = "Welch two-sample t-test",
    t = unname(tt$statistic), df = unname(tt$parameter),
    p_value = tt$p.value,
    label = symnum_original(tt$p.value),
    stringsAsFactors = FALSE
  )
}))
write.table(stats, file.path(tab_dir, "ttll12_gep_stage_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

y_min <- min(df$expression); y_max <- max(df$expression)
rng <- y_max - y_min
br_y <- y_max + c(0.07, 0.15, 0.23) * rng
star_y <- br_y + 0.04 * rng
tick_h <- 0.028 * rng
n_y <- y_min - 0.035 * rng

counts <- as.data.frame(table(df$group))
names(counts) <- c("group", "n")
counts$y <- n_y

bracket_layer <- function(i, j, y, label) {
  list(
    annotate("segment", x = i, xend = j, y = y, yend = y,
             linewidth = 0.5, colour = "black"),
    annotate("segment", x = i, xend = i, y = y - tick_h, yend = y,
             linewidth = 0.5, colour = "black"),
    annotate("segment", x = j, xend = j, y = y - tick_h, yend = y,
             linewidth = 0.5, colour = "black"),
    annotate("text", x = (i + j) / 2, y = y + 0.04 * rng, label = label,
             size = 6.5, fontface = "bold")
  )
}

set.seed(123)
p <- ggplot(df, aes(x = group, y = expression)) +
  geom_boxplot(aes(fill = group), width = 0.62, outlier.shape = NA,
               colour = "black", linewidth = 0.55) +
  geom_jitter(width = 0.17, height = 0, size = 1.35, alpha = 0.38,
              colour = "grey25", show.legend = FALSE) +
  scale_fill_manual(values = c(HD = "#2878B5", MGUS = "#9AC9DB",
                               SMM = "#F8AC8C", MM = "#C82423")) +
  bracket_layer(comps[[1]]$i, comps[[1]]$j, br_y[1], stats$label[1]) +
  bracket_layer(comps[[2]]$i, comps[[2]]$j, br_y[2], stats$label[2]) +
  bracket_layer(comps[[3]]$i, comps[[3]]$j, br_y[3], stats$label[3]) +
  geom_text(data = counts, aes(x = group, y = y, label = paste0("n = ", n)),
            inherit.aes = FALSE, size = 4.2) +
  scale_y_continuous(limits = c(y_min - 0.13 * rng, y_max + 0.30 * rng),
                     expand = expansion(mult = 0)) +
  labs(x = "Disease Stage", y = "TTLL12 Expression") +
  theme_classic(base_size = 13) +
  theme(
    axis.title.x = element_text(face = "bold", size = 14, margin = margin(t = 6)),
    axis.title.y = element_text(face = "bold", size = 15, margin = margin(r = 8)),
    axis.text.x = element_text(size = 13, colour = "black"),
    axis.text.y = element_text(size = 12, colour = "black"),
    axis.line = element_line(colour = "black", linewidth = 0.5),
    axis.ticks = element_line(colour = "black", linewidth = 0.5),
    legend.position = "none"
  )

ggsave(file.path(fig_dir, "ttll12_boxplot_gep_stage.pdf"), p,
       width = 5.4, height = 5.4)
ggsave(file.path(fig_dir, "ttll12_boxplot_gep_stage.png"), p,
       width = 5.4, height = 5.4, dpi = 300)

for (k in seq_len(nrow(stats))) {
  message(stats$comparison[k], ": ", stats$label[k],
          ", p = ", signif(stats$p_value[k], 4))
}
message("Wrote stage boxplot and stats table.")
