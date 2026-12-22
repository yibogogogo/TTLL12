#!/usr/bin/env Rscript
# Venn diagram of GSE39754 DEGs (|logFC| > 2, adj.P.Val < 0.05; 402 genes)
# and amino-acid-related genes (AAGs; 3284 genes).
#
# Usage:
#   Rscript scripts/07_venn_deg_aag.R [repo_root]
#
# Inputs (curated, committed):
#   - data/curated/gse39754_deg_lfc2.tsv      402 DEGs
#   - data/curated/aag_gene_set.tsv           3284 AAGs
#
# Outputs:
#   - results/figures/venn_gse39754_deg_aag.pdf / .png
#   - results/tables/venn_gse39754_deg_aag_counts.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggvenn)
})

curated_dir <- file.path(root, "data", "curated")
fig_dir <- file.path(root, "results", "figures")
tab_dir <- file.path(root, "results", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

deg <- read.delim(file.path(curated_dir, "gse39754_deg_lfc2.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
aag <- read.delim(file.path(curated_dir, "aag_gene_set.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)

deg_genes <- unique(deg$gene)
aag_genes <- unique(aag$gene)
stopifnot(length(deg_genes) == 402L, length(aag_genes) == 3284L)

deg_only <- setdiff(deg_genes, aag_genes)
overlap  <- intersect(deg_genes, aag_genes)
aag_only <- setdiff(aag_genes, deg_genes)
total <- length(union(deg_genes, aag_genes))

counts <- data.frame(
  region = c("DEGs only", "DEGs & AAGs", "AAGs only"),
  n = c(length(deg_only), length(overlap), length(aag_only)),
  pct = round(100 * c(length(deg_only), length(overlap), length(aag_only)) / total, 1),
  stringsAsFactors = FALSE
)
stopifnot(identical(counts$n, c(337L, 65L, 3219L)))
write.table(counts, file.path(tab_dir, "venn_gse39754_deg_aag_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

genes_list <- list(DEGs = deg_genes, AAGs = aag_genes)

p <- ggvenn(
  genes_list,
  fill_color = c("#9BBBE1", "#F09BA0"),
  fill_alpha = 0.5,
  stroke_size = 0,
  set_name_size = 10,
  text_size = 6,
  text_color = "black",
  show_percentage = TRUE,
  digits = 1
) +
  theme(
    plot.margin = margin(10, 10, 10, 10),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA)
  )

ggsave(file.path(fig_dir, "venn_gse39754_deg_aag.pdf"), p,
       width = 6.5, height = 4.6)
ggsave(file.path(fig_dir, "venn_gse39754_deg_aag.png"), p,
       width = 6.5, height = 4.6, dpi = 300)

for (i in seq_len(nrow(counts))) {
  message(counts$region[i], ": ", counts$n[i], " (", counts$pct[i], "%)")
}
message("Wrote Venn figure and counts table.")
