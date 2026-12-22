#!/usr/bin/env Rscript
# GO enrichment dot plot for the 725-gene MMRF blue module (15 selected terms:
# 5 BP, 5 CC, 5 MF). Values come from enrichGO() with the original gene list
# (blue_module_genes) and OrgDb org.Hs.eg.db.
#
# Outputs:
#   results/figures/wgcna_mmrf_blue_go_dotplot.pdf / .png

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages(library(ggplot2))

sel_file <- file.path(root, "data", "curated",
                      "wgcna_mmrf_go_enrichment_selected.tsv")
if (!file.exists(sel_file)) stop("Missing curated GO table: ", sel_file)
go <- read.delim(sel_file, check.names = FALSE, stringsAsFactors = FALSE)

go$GeneRatio_num <- vapply(strsplit(go$GeneRatio, "/"),
                           function(z) as.numeric(z[1]) / as.numeric(z[2]),
                           numeric(1))
# Factor order: keep reference order top-to-bottom inside each facet.
go$ONTOLOGY <- factor(go$ONTOLOGY, levels = c("BP", "CC", "MF"))
desired <- go$Description[order(match(go$ONTOLOGY, c("BP", "CC", "MF")),
                                go$display_order)]
go$Description <- factor(go$Description, levels = rev(unique(desired)))

p <- ggplot(go, aes(x = GeneRatio_num, y = Description,
                    colour = p.adjust, size = Count)) +
  geom_point() +
  scale_colour_gradient(low = "#B2182B", high = "#2166AC") +
  scale_size_continuous(range = c(2.5, 7.5)) +
  scale_x_continuous(breaks = c(0.025, 0.050, 0.075)) +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y",
             switch = "y") +
  labs(x = "GeneRatio", y = NULL) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
    strip.background = element_rect(fill = "grey85", colour = "black"),
    strip.placement = "outside",
    strip.text.y = element_text(face = "bold", angle = 0, size = 12),
    axis.text.y = element_text(size = 11, colour = "black"),
    axis.text.x = element_text(size = 10, colour = "black"),
    legend.position = "none",
    plot.margin = margin(5, 5, 5, 5)
  )

fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(fig_dir, "wgcna_mmrf_blue_go_dotplot.pdf"), p,
       width = 6.5, height = 7.2, device = cairo_pdf)
ggsave(file.path(fig_dir, "wgcna_mmrf_blue_go_dotplot.png"), p,
       width = 6.5, height = 7.2, dpi = 300)
message("Wrote GO dot plot.")
