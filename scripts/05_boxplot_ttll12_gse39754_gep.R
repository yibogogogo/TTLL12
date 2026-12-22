#!/usr/bin/env Rscript
# Combined TTLL12 boxplot: GSE39754 (CON vs MM) and GEP (HD vs MM).
# Welch two-sample t-test per panel; significance stars use the cutpoints
# of the original analysis (**** < 1e-4, *** < 1e-3, ** < 1e-2, * < 0.05).
#
# Usage:
#   Rscript scripts/05_boxplot_ttll12_gse39754_gep.R [repo_root]
#
# Outputs:
#   results/figures/ttll12_boxplot_gse39754_gep.pdf / .png
#   results/tables/ttll12_boxplot_stats.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

in_dir  <- file.path(root, "data", "processed")
fig_dir <- file.path(root, "results", "figures")
tab_dir <- file.path(root, "results", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ---- load data ----
gse <- readRDS(file.path(in_dir, "gse39754_symbol_log2.rds"))
meta <- read.delim(file.path(in_dir, "gse39754_sample_metadata.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(colnames(gse), meta$sample_id), "TTLL12" %in% rownames(gse))

gse_df <- data.frame(
  panel = "GSE39754",
  group = factor(ifelse(meta$group == "CON", "CON", "MM"), levels = c("CON", "MM")),
  expression = as.numeric(gse["TTLL12", ])
)

gep <- read.delim(file.path(root, "data", "curated", "gep_ttll12_expression.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
if (!"ttll12_log2" %in% names(gep)) stop("Missing ttll12_log2 column in curated GEP data.")
gep_df <- gep[gep$group %in% c("HD", "MM"), ]
gep_df <- data.frame(
  panel = "GEP",
  group = factor(gep_df$group, levels = c("HD", "MM")),
  expression = gep_df$ttll12_log2
)

if (sum(gse_df$group == "CON") != 6 || sum(gse_df$group == "MM") != 170) {
  stop("Unexpected GSE39754 group sizes.")
}
if (sum(gep_df$group == "HD") != 22 || sum(gep_df$group == "MM") != 414) {
  stop("Unexpected GEP group sizes.")
}

symnum_original <- function(p) {
  if (p < 1e-4) "****" else if (p < 1e-3) "***" else
    if (p < 1e-2) "**" else if (p < 0.05) "*" else "ns"
}

test_panel <- function(df) {
  tt <- t.test(expression ~ group, data = df)
  list(tt = tt, label = symnum_original(tt$p.value))
}

make_panel <- function(df, test, title, show_y_title = TRUE) {
  y_min <- min(df$expression); y_max <- max(df$expression)
  rng <- y_max - y_min
  br_y <- y_max + 0.06 * rng
  tick_h <- 0.025 * rng
  star_y <- br_y + 0.025 * rng
  n_y <- y_min - 0.12 * rng
  x_pos <- c(1, 2)
  counts <- as.data.frame(table(df$group))
  names(counts) <- c("group", "n")
  counts$y <- n_y

  p <- ggplot(df, aes(x = group, y = expression)) +
    geom_boxplot(aes(fill = group), width = 0.62, outlier.shape = NA,
                 colour = "black", linewidth = 0.55) +
    geom_jitter(width = 0.17, height = 0, size = 1.35, alpha = 0.38,
                colour = "grey25", show.legend = FALSE) +
    scale_fill_manual(values = c(CON = "#2878B5", HD = "#2878B5", MM = "#C82423")) +
    annotate("segment", x = x_pos[1], xend = x_pos[2], y = br_y, yend = br_y,
             linewidth = 0.5, colour = "black") +
    annotate("segment", x = x_pos[1], xend = x_pos[1],
             y = br_y - tick_h, yend = br_y, linewidth = 0.5, colour = "black") +
    annotate("segment", x = x_pos[2], xend = x_pos[2],
             y = br_y - tick_h, yend = br_y, linewidth = 0.5, colour = "black") +
    annotate("text", x = mean(x_pos), y = star_y, label = test$label,
             size = 6.5, fontface = "bold") +
    geom_text(data = counts,
              aes(x = group, y = y, label = paste0("n = ", n)),
              inherit.aes = FALSE, size = 4.2) +
    scale_y_continuous(limits = c(y_min - 0.18 * rng, y_max + 0.16 * rng),
                       expand = expansion(mult = 0)) +
    labs(x = NULL, y = if (show_y_title) "TTLL12 Expression" else NULL,
         title = title) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(face = "italic", size = 16, hjust = 0),
      axis.title.y = element_text(face = "bold", size = 15, margin = margin(r = 8)),
      axis.text.x = element_text(size = 14, colour = "black"),
      axis.text.y = element_text(size = 12, colour = "black"),
      axis.line = element_line(colour = "black", linewidth = 0.5),
      axis.ticks = element_line(colour = "black", linewidth = 0.5),
      legend.position = "none"
    )
  p
}

test_gse <- test_panel(gse_df)
test_gep <- test_panel(gep_df)

set.seed(123)
p1 <- make_panel(gse_df, test_gse, "GSE39754", show_y_title = TRUE)
p2 <- make_panel(gep_df, test_gep, "GEP", show_y_title = FALSE)
combined <- (p1 | p2) + plot_layout(widths = c(1, 1.08))

ggsave(file.path(fig_dir, "ttll12_boxplot_gse39754_gep.pdf"), combined,
       width = 6.5, height = 6.2)
ggsave(file.path(fig_dir, "ttll12_boxplot_gse39754_gep.png"), combined,
       width = 6.5, height = 6.2, dpi = 300)

summary_row <- function(panel, comparison, df, test) {
  a <- df$expression[df$group == levels(df$group)[1]]
  b <- df$expression[df$group == levels(df$group)[2]]
  data.frame(
    panel = panel,
    comparison = comparison,
    group_1 = levels(df$group)[1],
    group_2 = levels(df$group)[2],
    n_1 = length(a), n_2 = length(b),
    median_1 = median(a), median_2 = median(b),
    mean_1 = mean(a), mean_2 = mean(b),
    test = "Welch two-sample t-test",
    t = unname(test$tt$statistic),
    df = unname(test$tt$parameter),
    p_value = test$tt$p.value,
    label = test$label,
    stringsAsFactors = FALSE
  )
}

stats <- rbind(
  summary_row("GSE39754", "MM vs CON", gse_df, test_gse),
  summary_row("GEP", "MM vs HD", gep_df, test_gep)
)
write.table(stats, file.path(tab_dir, "ttll12_boxplot_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("GSE39754: ", test_gse$label, ", p = ", signif(test_gse$tt$p.value, 4))
message("GEP: ", test_gep$label, ", p = ", signif(test_gep$tt$p.value, 4))
message("Wrote boxplot figures and stats table.")
