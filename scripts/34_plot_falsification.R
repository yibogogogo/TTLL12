#!/usr/bin/env Rscript
# Figures for the falsification checks.
# Outputs: results/figures/deep_falsify_*.png/pdf

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages(library(ggplot2))

tab <- file.path(root, "results", "tables")
fig <- file.path(root, "results", "figures")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
save_fig <- function(p, base, width, height) {
  ggsave(paste0(base, ".png"), p, width = width, height = height, dpi = 300)
  ggsave(paste0(base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
}

pc <- read.delim(file.path(tab, "deep_falsify_pc_spline.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
p1 <- ggplot(pc, aes(x = raw_rho, y = spline_partial_rho)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(aes(colour = spline_fdr < 0.05), size = 1.5, alpha = 0.75) +
  scale_colour_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "grey70")) +
  labs(x = "Raw Spearman rho", y = "PC-spline partial correlation rho",
       title = "Robust cross-compartment pairs: PC-score spline adjustment (n=124)",
       colour = "Spline FDR<0.05") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank())
save_fig(p1, file.path(fig, "deep_falsify_pc_spline"), 6, 5.5)

sh <- read.delim(file.path(tab, "deep_falsify_shared_genes.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
p2 <- ggplot(sh, aes(x = original_rho, y = rho_no_shared,
                     colour = n_shared > 0)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 1.5, alpha = 0.75) +
  scale_colour_manual(values = c(`TRUE` = "#377EB8", `FALSE` = "grey65")) +
  labs(x = "Original rho", y = "rho after removing shared genes",
       title = "Cross-compartment pairs after removing genes shared by both sets",
       colour = "Any shared gene") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank())
save_fig(p2, file.path(fig, "deep_falsify_shared"), 6, 5.5)

mod <- read.delim(file.path(tab, "deep_falsify_ttll12_module.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
mod <- head(mod[order(-abs(mod$module_rho)), ], 15)
mod$wbm_program <- factor(mod$wbm_program, levels = rev(mod$wbm_program))
p3 <- ggplot(mod, aes(x = module_rho, y = wbm_program, fill = module_rho > 0)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC")) +
  labs(x = "Spearman rho (blue-module score vs WBM program)", y = NULL,
       title = "TTLL12 WGCNA blue-module score cross-compartment correlations") +
  theme_bw(base_size = 9) +
  theme(legend.position = "none", panel.grid.minor = element_blank())
save_fig(p3, file.path(fig, "deep_falsify_module"), 7, 5.5)

cd8 <- read.delim(file.path(tab, "deep_falsify_cd8_interaction.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
cd8$label <- paste(cd8$endpoint, cd8$model, sep = ": ")
p4 <- ggplot(cd8, aes(x = int_HR, y = label, colour = endpoint)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.2) +
  geom_point(size = 1.8) +
  scale_x_log10() +
  labs(x = "Interaction HR (95% CI)", y = NULL, colour = "Endpoint",
       title = "CD8 T-cell x TTLL12 interaction robustness checks") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank())
save_fig(p4, file.path(fig, "deep_falsify_cd8"), 7, 4.5)

gr <- read.delim(file.path(tab, "deep_falsify_granulocyte.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
p5 <- ggplot(gr, aes(x = HR, y = score, colour = endpoint)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.2) +
  geom_point(size = 1.8) +
  facet_wrap(~ endpoint) +
  scale_x_log10() +
  labs(x = "HR per baseline SD (95% CI; PC spline + b2m + clinical)",
       y = NULL, colour = "Endpoint",
       title = "Granulocyte/eosinophil survival after PC spline + b2m adjustment") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "none")
save_fig(p5, file.path(fig, "deep_falsify_granulocyte"), 8, 4.5)
message("Falsification figures written.")
