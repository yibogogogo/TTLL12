#!/usr/bin/env Rscript
# Figures for the extended Astra-plan WBM microenvironment analysis.
#
# Outputs (results/figures/):
#   deep_cross_compartment_heatmap.png/pdf
#   deep_cross_top_pairs.png/pdf
#   deep_deconv_method_concordance.png/pdf
#   deep_survival_new_top.png/pdf
#   deep_survival_adjusted_top.png/pdf
#   deep_interaction_top.png/pdf
#   deep_type17_gene_forest.png/pdf
#   deep_type17_subscores.png/pdf
#   deep_type17_program_corr.png/pdf
#   deep_longitudinal_top.png/pdf

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages(library(ggplot2))

cur <- file.path(root, "data", "curated")
tab <- file.path(root, "results", "tables")
fig <- file.path(root, "results", "figures")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

save_png_pdf <- function(p, base, width, height) {
  ggsave(paste0(base, ".png"), p, width = width, height = height, dpi = 300)
  ggsave(paste0(base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
}

# ---- 1. cross-compartment full heatmap ----
cv <- read.delim(file.path(tab, "deep_cross_compartment_corr.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
cv$cd138_feature <- factor(cv$cd138_feature, levels = unique(cv$cd138_feature))
# preserve a readable order by WBM program name
cv$wbm_program <- factor(cv$wbm_program, levels = sort(unique(cv$wbm_program)))
p1 <- ggplot(cv, aes(x = wbm_program, y = cd138_feature, fill = rho)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-0.5, 0.5), oob = scales::squish,
                       na.value = "grey90") +
  labs(x = NULL, y = NULL, fill = "Spearman rho",
       title = "CD138+ tumor programs vs WBM microenvironment programs (n=326 paired baseline)") +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5.5),
        axis.text.y = element_text(size = 6.5),
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"))
save_png_pdf(p1, file.path(fig, "deep_cross_compartment_heatmap"), 16, 10)

# ---- 2. robust cross-compartment pairs: raw vs partial ----
cc <- merge(cv, read.delim(file.path(tab, "deep_cross_compartment_partial.tsv"),
                          check.names = FALSE, stringsAsFactors = FALSE)[,
            c("cd138_feature", "wbm_program", "partial_rho", "partial_p", "partial_fdr")],
            by = c("cd138_feature", "wbm_program"))
cc <- merge(cc, read.delim(file.path(tab, "deep_cross_compartment_perm.tsv"),
                           check.names = FALSE, stringsAsFactors = FALSE)[,
            c("cd138_feature", "wbm_program", "empirical_p", "empirical_fdr")],
            by = c("cd138_feature", "wbm_program"))
sel <- cc[cc$fdr < 0.05 & cc$partial_fdr < 0.05 & cc$empirical_fdr < 0.05, ]
sel <- head(sel[order(sel$p), ], 20)
sel$label <- paste(sel$cd138_feature, sel$wbm_program, sep = " || ")
long <- rbind(
  data.frame(label = sel$label, type = "raw rho", rho = sel$rho),
  data.frame(label = sel$label, type = "partial rho", rho = sel$partial_rho)
)
long$type <- factor(long$type, levels = c("raw rho", "partial rho"))
long$label <- factor(long$label, levels = rev(sel$label))
p2 <- ggplot(long, aes(x = rho, y = label, colour = type)) +
  geom_point(size = 1.8) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c("raw rho" = "#B2182B", "partial rho" = "#2166AC")) +
  labs(x = "Spearman rho (raw vs partial adjusted for PC score, ISS, age, sex, site)",
       y = NULL, colour = NULL,
       title = "Cross-compartment pairs significant in raw, partial and permutation tests") +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = 7), panel.grid.minor = element_blank())
save_png_pdf(p2, file.path(fig, "deep_cross_top_pairs"), 11, 7)

# ---- 3. decon method concordance ----
sm <- read.delim(file.path(tab, "deep_deconv_method_summary.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
methods <- sort(unique(c(sm$method1, sm$method2)))
mat <- matrix(NA_real_, length(methods), length(methods),
              dimnames = list(methods, methods))
diag(mat) <- 1
for (i in seq_len(nrow(sm))) {
  mat[sm$method1[i], sm$method2[i]] <- sm$rho.median[i]
  mat[sm$method2[i], sm$method1[i]] <- sm$rho.median[i]
}
hd <- as.data.frame(as.table(mat), stringsAsFactors = FALSE)
names(hd) <- c("method1", "method2", "rho")
p3 <- ggplot(hd, aes(x = method1, y = method2, fill = rho)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1), na.value = "grey90") +
  labs(x = NULL, y = NULL, fill = "median rho",
       title = "Cross-method deconvolution concordance (326 paired baseline)") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"))
save_png_pdf(p3, file.path(fig, "deep_deconv_method_concordance"), 7, 6)

# ---- 4. top new survival scores ----
su <- read.delim(file.path(tab, "deep_survival_new_scores.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
su$label <- paste(su$method, su$feature, sep = ": ")
top <- do.call(rbind, lapply(c("PFS", "OS"), function(ep) {
  d <- su[su$endpoint == ep, ]
  head(d[order(d$p), ], 10)
}))
top$endpoint <- factor(top$endpoint, levels = c("PFS", "OS"))
top$label <- factor(top$label, levels = rev(unique(top$label)))
p4 <- ggplot(top, aes(x = HR, y = label, colour = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.2) +
  geom_point(size = 1.8) +
  facet_wrap(~ endpoint, ncol = 1, scales = "free_y") +
  scale_x_log10() +
  labs(x = "HR per baseline SD (95% CI)", y = NULL, colour = "Method",
       title = "Top univariate survival associations of new WBM/deconvolution scores") +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = 7), panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"))
save_png_pdf(p4, file.path(fig, "deep_survival_new_top"), 10, 9)

# ---- 5. adjusted survival top ----
ad <- read.delim(file.path(tab, "deep_survival_adjusted_new.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
ad <- ad[ad$model == "plus_pc_ISS_age_sex_site", ]
ad$label <- paste(ad$method, ad$feature, sep = ": ")
topa <- do.call(rbind, lapply(c("PFS", "OS"), function(ep) {
  d <- ad[ad$endpoint == ep, ]
  head(d[order(d$p), ], 8)
}))
topa$endpoint <- factor(topa$endpoint, levels = c("PFS", "OS"))
topa$label <- factor(topa$label, levels = rev(unique(topa$label)))
p5 <- ggplot(topa, aes(x = HR, y = label, colour = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.2) +
  geom_point(size = 1.8) +
  facet_wrap(~ endpoint, ncol = 1, scales = "free_y") +
  scale_x_log10() +
  labs(x = "HR per baseline SD (95% CI), adjusted for PC score, ISS, age, sex, site",
       y = NULL, colour = "Method",
       title = "Adjusted survival associations of new WBM/deconvolution scores") +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = 7), panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"))
save_png_pdf(p5, file.path(fig, "deep_survival_adjusted_top"), 10, 8)

# ---- 6. interaction top ----
inter <- read.delim(file.path(tab, "deep_interaction_cox.tsv"),
                    check.names = FALSE, stringsAsFactors = FALSE)
inter <- inter[is.finite(inter$int_HR) & abs(log(inter$int_HR)) < 2, ]
inter$label <- paste(inter$method, inter$feature, inter$endpoint, sep = ": ")
ti <- head(inter[order(inter$int_p), ], 15)
ti$label <- factor(ti$label, levels = rev(ti$label))
p6 <- ggplot(ti, aes(x = int_HR, y = label, colour = endpoint)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = int_lower, xmax = int_upper), width = 0.2) +
  geom_point(size = 1.8) +
  scale_x_log10() +
  labs(x = "Interaction HR (95% CI)", y = NULL, colour = "Endpoint",
       title = "Top TTLL12 x microenvironment interaction terms (nominal)") +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = 7), panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"))
save_png_pdf(p6, file.path(fig, "deep_interaction_top"), 10, 7)

# ---- 7. Type17 gene-level Cox forest ----
gc <- read.delim(file.path(tab, "deep_type17_gene_cox.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
gc <- gc[gc$endpoint == "PFS", ]
gc <- gc[order(gc$HR), ]
gc$gene <- factor(gc$gene, levels = gc$gene)
p7 <- ggplot(gc, aes(x = HR, y = gene)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.2) +
  geom_point(size = 1.6, colour = "#B2182B") +
  scale_x_log10() +
  labs(x = "PFS HR per SD of gene expression (95% CI)", y = NULL,
       title = "Type17 marker-set genes: gene-level PFS associations") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"))
save_png_pdf(p7, file.path(fig, "deep_type17_gene_forest"), 7, 7)

# ---- 8. Type17 subscores ----
subs <- read.delim(file.path(tab, "deep_type17_subscores.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
p8 <- ggplot(subs, aes(x = HR, y = score, colour = endpoint)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lower, xmax = upper), width = 0.2) +
  geom_point(size = 1.8) +
  facet_wrap(~ endpoint) +
  scale_x_log10() +
  labs(x = "HR per SD (95% CI)", y = NULL, colour = "Endpoint",
       title = "Type17 marker-set subscores and alternative Th17 signature") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"))
save_png_pdf(p8, file.path(fig, "deep_type17_subscores"), 9, 4.5)

# ---- 9. Type17 correlations with WBM/deconv scores ----
pc <- read.delim(file.path(tab, "deep_type17_program_corr.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
pc <- head(pc[order(-abs(pc$rho)), ], 20)
pc$label <- paste(pc$method, pc$feature, sep = ": ")
pc$label <- factor(pc$label, levels = rev(pc$label))
p9 <- ggplot(pc, aes(x = rho, y = label, fill = rho > 0)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC")) +
  labs(x = "Spearman rho with Type17 score", y = NULL,
       title = "Type17 marker score correlates with hematopoietic/myeloid programs") +
  theme_bw(base_size = 9) +
  theme(legend.position = "none", axis.text.y = element_text(size = 7),
        panel.grid.minor = element_blank(),
        plot.title = element_text(hjust = 0.5, face = "bold"))
save_png_pdf(p9, file.path(fig, "deep_type17_program_corr"), 9, 6)

# ---- 10. longitudinal top interaction nominal ----
lo <- read.delim(file.path(tab, "deep_longitudinal_ttll12.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
lo <- head(lo[order(lo$p_ttll12), ], 20)
lo$label <- paste(lo$method, lo$feature, lo$timepoint, sep = " | ")
lo$label <- factor(lo$label, levels = rev(lo$label))
lo$lo <- lo$beta_ttll12 - 1.96 * lo$se_ttll12
lo$hi <- lo$beta_ttll12 + 1.96 * lo$se_ttll12
p10 <- ggplot(lo, aes(x = beta_ttll12, y = label, colour = timepoint)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2) +
  geom_point(size = 1.6) +
  labs(x = "TTLL12 beta for post-baseline change (SD units; 95% CI)", y = NULL,
       colour = "Timepoint",
       title = "Top nominal TTLL12 x time-point change associations (no FDR<0.05)") +
  theme_bw(base_size = 8) +
  theme(axis.text.y = element_text(size = 6.5), panel.grid.minor = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5, face = "bold"))
save_png_pdf(p10, file.path(fig, "deep_longitudinal_top"), 11, 7)

message("Deep-result figures written.")
