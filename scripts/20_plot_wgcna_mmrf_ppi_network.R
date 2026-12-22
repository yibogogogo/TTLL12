#!/usr/bin/env Rscript
# TTLL12 PPI network: TTLL12 plus 41 interactors from BioGRID/IntAct/STRING
# (src: ppi_ttll12_nodes.tsv / ppi_ttll12_edges.tsv). Styled after the
# Cytoscape network figure: yellow rounded nodes, grey edges.
#
# Outputs:
#   results/figures/ppi_ttll12_network.pdf / .png

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(igraph)
  library(ggraph)
  library(ggplot2)
})

cur <- file.path(root, "data", "curated")
nodes <- read.delim(file.path(cur, "ppi_ttll12_nodes.tsv"),
                    check.names = FALSE, stringsAsFactors = FALSE)
edges <- read.delim(file.path(cur, "ppi_ttll12_edges.tsv"),
                    check.names = FALSE, stringsAsFactors = FALSE)
if (!"gene_symbol" %in% colnames(nodes)) nodes$gene_symbol <- nodes[[1]]

g <- graph_from_data_frame(edges, vertices = nodes, directed = FALSE)
stopifnot(vcount(g) == 42L, "TTLL12" %in% V(g)$name, ecount(g) == 41L)

# Star-like radial layout; TTLL12 at the centre, interactors around it.
set.seed(123)
lay <- layout_with_fr(g, niter = 2000)
lay <- lay - matrix(colMeans(lay), nrow(lay), 2, byrow = TRUE)
# fix central node at origin if it ended up elsewhere
idx_tt <- match("TTLL12", V(g)$name)
lay[idx_tt, ] <- c(0, 0)
# scale others onto a ring-like radius with jittered angle for readability
others <- setdiff(seq_len(vcount(g)), idx_tt)
ang <- atan2(lay[others, 2], lay[others, 1])
ord <- rank(atan2(lay[others, 2], lay[others, 1]))
theta <- 2 * pi * (ord - 1) / length(others)
rad <- 0.55 + 0.12 * (rank(sqrt(rowSums(lay[others, ]^2))) / length(others))
lay[others, 1] <- rad * cos(theta) * 1.25
lay[others, 2] <- rad * sin(theta)

p <- ggraph(g, layout = "manual", x = lay[, 1], y = lay[, 2]) +
  geom_edge_link(colour = "grey45", width = 0.45, alpha = 0.9) +
  geom_node_label(aes(label = name), fill = "#FBC02D", colour = "black",
                  size = 3.6, label.r = unit(0.12, "lines"),
                  label.padding = unit(0.22, "lines"), fontface = "plain",
                  family = "sans") +
  coord_equal(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(10, 10, 10, 10))

fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(fig_dir, "ppi_ttll12_network.pdf"), p,
       width = 7.2, height = 6.7, device = cairo_pdf)
ggsave(file.path(fig_dir, "ppi_ttll12_network.png"), p,
       width = 7.2, height = 6.7, dpi = 300)
message("Wrote PPI network figure (", vcount(g), " nodes, ", ecount(g), " edges).")
