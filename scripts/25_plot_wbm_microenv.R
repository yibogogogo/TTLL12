#!/usr/bin/env Rscript
# Figures for the WBM microenvironment multi-method / cross-validation analysis.
#
# Outputs (results/figures/):
#   wbm_type17_forest.png/pdf
#   wbm_type17_km_os.png/pdf
#   wbm_type17_km_pfs.png/pdf
#   wbm_type17_method_scatter.png/pdf
#   wbm_method_concordance.png/pdf
#   wbm_longitudinal_top28.png/pdf
#   wbm_longitudinal_top29.png/pdf

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(survival)
})

cur <- file.path(root, "data", "curated")
tab <- file.path(root, "results", "tables")
fig <- file.path(root, "results", "figures")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)

base <- read.delim(file.path(cur, "wbm_baseline_samples.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
read_scores <- function(file) {
  d <- read.delim(file.path(cur, file), check.names = FALSE,
                  stringsAsFactors = FALSE)
  m <- data.matrix(d[, -1, drop = FALSE]); rownames(m) <- d$sample_id; m
}
s28ss <- read_scores("wbm_scores28_ssgsea_z.tsv")
s28z <- read_scores("wbm_scores28_meanz_z.tsv")
s28rank <- read_scores("wbm_scores28_rankmean_z.tsv")
t17ss <- s28ss[base$sample_id, "Type 17 T helper cell"]
t17z <- s28z[base$sample_id, "Type 17 T helper cell"]
t17r <- s28rank[base$sample_id, "Type 17 T helper cell"]

# ---- 1. forest plot: Type17 HR across methods and adjustment models ----
tm <- read.delim(file.path(tab, "wbm_type17_models.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
keep_models <- c("unadjusted", "plus_pcscore_ISS_age_sex_site",
                 "plus_flowPC_ISS_age_sex_site",
                 "plus_GEP_ISS_pcscore_age_sex_site")
mlab <- c(
  unadjusted = "Unadjusted",
  plus_pcscore_ISS_age_sex_site = "+ PC score, ISS, age, sex, site",
  plus_flowPC_ISS_age_sex_site = "+ flow PC%, ISS, age, sex, site",
  plus_GEP_ISS_pcscore_age_sex_site = "+ GEP risk, PC score, ISS, age, sex, site"
)
d <- tm[tm$model %in% keep_models, ]
d$model_lab <- factor(mlab[d$model], levels = rev(unname(mlab)))
d$method <- factor(d$method, levels = c("ssGSEA", "mean_z", "rankmean"),
                   labels = c("ssGSEA", "Mean z", "Rank-mean"))
d$endpoint <- factor(d$endpoint, levels = c("OS", "PFS"))
p_forest <- ggplot(d, aes(x = model_lab, y = HR, colour = method)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45") +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.18,
                position = position_dodge(width = 0.5)) +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +
  scale_y_log10() +
  coord_flip() +
  facet_wrap(~ endpoint, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = "Hazard ratio per baseline SD (95% CI)",
       title = "Type 17 T-helper marker score: cross-validation",
       colour = "Scoring method") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "top",
        plot.title = element_text(face = "bold", hjust = 0.5),
        strip.background = element_rect(fill = "grey90"))
ggsave(file.path(fig, "wbm_type17_forest.png"), p_forest,
       width = 9, height = 8, dpi = 300)
ggsave(file.path(fig, "wbm_type17_forest.pdf"), p_forest,
       width = 9, height = 8, device = cairo_pdf)

# ---- 2. KM by Type17 tertile ----
tert <- cut(t17ss, breaks = quantile(t17ss, probs = 0:3 / 3),
            include.lowest = TRUE, labels = c("Low", "Mid", "High"))
km_plot <- function(ep) {
  tm <- if (ep == "OS") base$os_time else base$pfs_time
  ev <- if (ep == "OS") base$os_event else base$pfs_event
  fit <- survfit(Surv(tm, ev) ~ tert)
  pval <- 1 - pchisq(survdiff(Surv(tm, ev) ~ tert)$chisq, 2)
  draw <- function() {
    par(mar = c(5, 5, 5, 2), mgp = c(3.2, 0.8, 0))
    plot(fit, col = c("#377EB8", "grey55", "#E41A1C"), lwd = 2.2,
         xlab = "Months", ylab = paste0(ep, " probability"),
         xlim = c(0, 180), mark.time = FALSE, bty = "l",
         main = paste0("Type 17 marker score tertiles: ", ep))
    mtext(sprintf("n=354 (118/118/118); log-rank p = %.3g", pval),
          side = 3, line = 0.3, cex = 0.85)
    legend("topright", legend = c("Low", "Mid", "High"),
           col = c("#377EB8", "grey55", "#E41A1C"), lwd = 2.2, bty = "n")
  }
  png(file.path(fig, paste0("wbm_type17_km_", tolower(ep), ".png")),
      width = 6.2, height = 6, units = "in", res = 300, bg = "white")
  draw(); dev.off()
  pdf(file.path(fig, paste0("wbm_type17_km_", tolower(ep), ".pdf")),
      width = 6.2, height = 6, bg = "white")
  draw(); dev.off()
}
km_plot("OS")
km_plot("PFS")

# ---- 3. Type17 score method scatter ----
sc <- data.frame(
  mean_z = t17z, rankmean = t17r, ssGSEA = t17ss,
  site = base$site
)
p_m1 <- ggplot(sc, aes(x = mean_z, y = ssGSEA, colour = site)) +
  geom_point(alpha = 0.55, size = 1.1) +
  labs(x = "Mean z-score", y = "ssGSEA z-score",
       title = sprintf("Type17 score: r = %.2f",
                       cor(sc$mean_z, sc$ssGSEA))) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none")
p_m2 <- ggplot(sc, aes(x = rankmean, y = ssGSEA, colour = site)) +
  geom_point(alpha = 0.55, size = 1.1) +
  labs(x = "Rank-mean z-score", y = "ssGSEA z-score",
       title = sprintf("Type17 score: r = %.2f",
                       cor(sc$rankmean, sc$ssGSEA))) +
  theme_bw(base_size = 10)
p_sc <- p_m1 + p_m2 + plot_layout(ncol = 2)
ggsave(file.path(fig, "wbm_type17_method_scatter.png"), p_sc,
       width = 10, height = 4.2, dpi = 300)
ggsave(file.path(fig, "wbm_type17_method_scatter.pdf"), p_sc,
       width = 10, height = 4.2, device = cairo_pdf)

# ---- 4. method concordance summary ----
mv <- read.delim(file.path(cur, "wbm_method_validation.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
comp_lab <- c(
  custom_ssGSEA_vs_old_GSVA = "ssGSEA vs old GSVA (29)",
  ssGSEA_vs_meanz = "ssGSEA vs mean-z (28+29)",
  ssGSEA_vs_rankmean = "ssGSEA vs rank-mean (28)",
  meanz_vs_rankmean = "mean-z vs rank-mean (28)"
)
mv$comparison <- factor(comp_lab[mv$comparison], levels = rev(unname(comp_lab)))
p_c1 <- ggplot(mv, aes(x = comparison, y = r)) +
  geom_boxplot(fill = "grey85", outlier.size = 0.5) +
  geom_jitter(width = 0.12, size = 0.7, alpha = 0.5) +
  coord_flip() +
  labs(x = NULL, y = "Per-feature Pearson r",
       title = "Scoring-method concordance") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank())
cm <- read.delim(file.path(cur, "wbm_cibersort_vs_marker.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
cm$pair <- paste(cm$cibersort_cell, cm$marker_cell, sep = " ↔ ")
cm$pair <- factor(cm$pair, levels = cm$pair[order(cm$r)])
p_c2 <- ggplot(cm, aes(x = pair, y = r)) +
  geom_col(fill = ifelse(cm$r > 0, "#E41A1C", "#377EB8"), width = 0.7) +
  coord_flip() +
  labs(x = NULL, y = "Pearson r",
       title = "CIBERSORT vs 28-marker ssGSEA (baseline 326)") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank())
p_conc <- p_c1 + p_c2 + plot_layout(widths = c(1, 1.3))
ggsave(file.path(fig, "wbm_method_concordance.png"), p_conc,
       width = 12, height = 5.2, dpi = 300)
ggsave(file.path(fig, "wbm_method_concordance.pdf"), p_conc,
       width = 12, height = 5.2, device = cairo_pdf)

# ---- 5. longitudinal top changes A -> B ----
long <- read.delim(file.path(tab, "wbm_longitudinal_A_to_B.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
for (meth in c("s28_ssGSEA", "s29_ssGSEA")) {
  d <- long[long$method == meth & !is.na(long$fdr) & long$fdr < 0.05, ]
  d <- head(d[order(-abs(d$median_diff_sd)), ], 12)
  d$feature <- factor(d$feature, levels = rev(d$feature))
  p <- ggplot(d, aes(x = median_diff_sd, y = feature,
                     fill = median_diff_sd > 0)) +
    geom_col(width = 0.72) +
    scale_fill_manual(values = c(`TRUE` = "#E41A1C", `FALSE` = "#377EB8")) +
    labs(x = "Median paired change, A -> B (baseline SD units)",
         y = NULL,
         title = paste0(meth, ": baseline -> post-induction (n=189 paired)")) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "none",
          plot.title = element_text(hjust = 0.5))
  out <- file.path(fig, paste0("wbm_longitudinal_top", sub("s|_ssGSEA", "", meth), ".png"))
  out <- if (meth == "s28_ssGSEA") file.path(fig, "wbm_longitudinal_top28.png") else
    file.path(fig, "wbm_longitudinal_top29.png")
  ggsave(out, p, width = 8, height = 6.5, dpi = 300)
  ggsave(sub("\\.png$", ".pdf", out), p, width = 8, height = 6.5,
         device = cairo_pdf)
}
message("WBM figures written.")
