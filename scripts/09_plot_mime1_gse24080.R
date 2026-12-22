#!/usr/bin/env Rscript
# Recreate the Mime1 feature-selection figure for GSE24080 (Dataset1):
#   left  = UpSet plot of genes selected by each of 18 ML methods
#           (Mime1::core_feature_select style)
#   right = frequency of the top 9 selected genes
#           (Mime1::core_feature_rank style)
#
# Usage:
#   Rscript scripts/09_plot_mime1_gse24080.R [repo_root]
#
# Outputs:
#   results/figures/mime1_gse24080_feature_selection.pdf / .png
#   results/tables/mime1_gse24080_pattern_summary.tsv
#   results/tables/mime1_gse24080_gene_frequency.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(UpSetR)
  library(ggplot2)
  library(DOSE)
  library(patchwork)
  library(grid)
  library(png)
})

tab_dir <- file.path(root, "results", "tables")
fig_dir <- file.path(root, "results", "figures")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

res <- read.delim(file.path(root, "data", "curated", "mime1_gse24080_feature_screen.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
names(res) <- c("method", "selected.fea")

stopifnot(length(unique(res$method)) == 18L,
          length(unique(res$selected.fea)) == 9L,
          nrow(res) == 156L)

# ---- gene frequency summary ----
freq <- sort(table(res$selected.fea), decreasing = TRUE)
gene_freq <- data.frame(gene = names(freq), n_methods = as.integer(freq),
                        stringsAsFactors = FALSE)
write.table(gene_freq, file.path(tab_dir, "mime1_gse24080_gene_frequency.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- shared-selection pattern summary (6 genes x 18 methods, 3 genes x 16) ----
methods <- unique(res$method)
pat <- vapply(gene_freq$gene, function(g) {
  paste(as.integer(methods %in% res$method[res$selected.fea == g]), collapse = "")
}, character(1))
pat_summary <- do.call(rbind, lapply(unique(pat), function(p) {
  genes <- gene_freq$gene[pat == p]
  data.frame(pattern = p, n_genes = length(genes),
             n_methods = sum(strsplit(p, "")[[1]] == "1"),
             genes = paste(genes, collapse = ";"), stringsAsFactors = FALSE)
}))
pat_summary <- pat_summary[order(-pat_summary$n_genes), ]
write.table(pat_summary, file.path(tab_dir, "mime1_gse24080_pattern_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- left: UpSet plot (same parameters as Mime1::core_feature_select) ----
core_feature_list <- list()
for (m in methods) {
  core_feature_list[[m]] <- res[res$method == m, "selected.fea"]
}

u <- upset(
  fromList(core_feature_list),
  sets = names(core_feature_list),
  order.by = "freq",
  nintersects = NA,
  mb.ratio = c(0.6, 0.4),
  keep.order = TRUE,
  mainbar.y.label = "Shared gene number",
  sets.x.label = "Total gene number",
  point.size = 2,
  line.size = 1,
  text.scale = 1.2,
  sets.bar.color = "#E18727",
  main.bar.color = "#B09C85",
  matrix.color = "#ADB6B6",
  shade.color = "#B09C85"
)

upset_png <- tempfile(fileext = ".png")
png(upset_png, width = 6.6, height = 6.94, units = "in", res = 300, bg = "white")
print(u)
dev.off()
upset_img <- readPNG(upset_png)

# ---- right: top-9 gene frequency plot (same code as Mime1::core_feature_rank) ----
tmp <- as.data.frame(table(res$selected.fea))
tmp$Var1 <- gsub("\\.", "-", tmp$Var1)
tmp <- tmp[order(tmp$Freq, decreasing = FALSE), ]
tmp$Var1 <- factor(tmp$Var1, levels = tmp$Var1)
colnames(tmp)[2] <- "Frequence"

top <- 9
p_rank <- ggplot(tmp[(nrow(tmp) - top + 1):nrow(tmp), ],
                 aes(x = Var1, y = Frequence)) +
  geom_segment(aes(x = Var1, xend = Var1, y = 0, yend = Frequence),
               color = "#B09C85") +
  geom_point(aes(size = Frequence), color = "#E18727", alpha = 0.5) +
  DOSE::theme_dose(10) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
    plot.title = element_text(hjust = 0.5),
    panel.background = element_rect(fill = "white")
  ) +
  labs(y = "Frequence of screening", x = "",
       title = paste("Top", top, "selected genes")) +
  coord_flip()

left <- wrap_elements(full = rasterGrob(upset_img, interpolate = TRUE))
combined <- left + p_rank + plot_layout(widths = c(1.35, 1))

ggsave(file.path(fig_dir, "mime1_gse24080_feature_selection.pdf"), combined,
       width = 11.5, height = 6.94)
ggsave(file.path(fig_dir, "mime1_gse24080_feature_selection.png"), combined,
       width = 11.5, height = 6.94, dpi = 300)

message("Gene frequency:")
print(gene_freq)
message("Pattern summary:")
print(pat_summary[, c("n_methods", "n_genes", "genes")])
message("Wrote Mime1 feature-selection figure and summary tables.")
