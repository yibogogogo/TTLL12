#!/usr/bin/env Rscript
# TTLL12 Kaplan-Meier curves for five cohort/endpoint combinations.
# Grouping is the original survminer::surv_cutpoint() rule, re-implemented
# in 11_prepare_survival_data.R via maxstat::maxstat.test().
# Individual figures are written for:
#   GSE136337 PFS, GSE24080 EFS, GSE24080 OS, GSE136337 OS, MMRF OS
#
# Usage:
#   Rscript scripts/12_plot_survival_curves.R [repo_root]

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(survival)
  library(ggplot2)
})

curated_dir <- file.path(root, "data", "curated")
fig_dir <- file.path(root, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

panels <- data.frame(
  id       = c("gse136337_pfs", "gse24080_efs", "gse24080_os",
               "gse136337_os", "mmrf_os"),
  cohort   = c("GSE136337", "GSE24080", "GSE24080",
               "GSE136337", "MMRF"),
  endpoint = c("PFS", "EFS", "OS", "OS", "OS"),
  ylab     = c("Progression-Free Survival", "Event-Free Survival",
               "Overall Survival", "Overall Survival", "Overall Survival"),
  x_limit  = c(5000, 3000, 8200, 5300, 2000),
  x_breaks = c("0,1000,2000,3000,4000,5000",
               "0,1000,2000,3000",
               "0,2000,4000,6000,8000",
               "0,1000,2000,3000,4000,5000",
               "0,500,1000,1500,2000"),
  stringsAsFactors = FALSE
)

fmt_p <- function(p) {
  if (p < 1e-4) return("p < 0.0001")
  paste0("p = ", as.character(round(p, 4)))
}

for (i in seq_len(nrow(panels))) {
  p <- panels[i, ]
  f <- file.path(curated_dir, paste0("survival_ttll12_", p$id, ".tsv"))
  if (!file.exists(f)) stop("Curated survival file not found: ", f)
  d <- read.delim(f, check.names = FALSE, stringsAsFactors = FALSE)
  d$group <- factor(d$group, levels = c("Low", "High"))

  n_low <- sum(d$group == "Low")
  n_high <- sum(d$group == "High")
  legend_labels <- c(paste0("Low (n = ", n_low, ")"),
                     paste0("High (n = ", n_high, ")"))

  ok <- complete.cases(d$time, d$event, d$ttll12_expr)
  d_fit <- d[ok, ]
  fit <- survfit(Surv(time, event) ~ group, data = d_fit)
  fit_sd <- survdiff(Surv(time, event) ~ group, data = d_fit)
  cox <- coxph(Surv(time, event) ~ group, data = d_fit)
  cox_s <- summary(cox)
  p_lr <- 1 - pchisq(fit_sd$chisq, df = 1)
  hr <- cox_s$conf.int[1, "exp(coef)"]
  hr_lo <- cox_s$conf.int[1, "lower .95"]
  hr_hi <- cox_s$conf.int[1, "upper .95"]

  stat_label <- paste0(fmt_p(p_lr),
                       "  HR = ", sprintf("%.2f", hr),
                       " (", sprintf("%.2f", hr_lo), "-",
                       sprintf("%.2f", hr_hi), ")")

  # Extract step-curve coordinates and censor marks from the survfit object.
  sf <- summary(fit, censored = TRUE)
  grp <- factor(sub("^group=", "", as.character(sf$strata)),
                levels = c("Low", "High"))
  step_df <- data.frame(time = sf$time, surv = sf$surv, group = grp)
  origin <- data.frame(time = 0, surv = 1,
                       group = factor(c("Low", "High"), levels = c("Low", "High")))
  step_df <- rbind(origin, step_df)
  step_df <- step_df[order(step_df$group, step_df$time), ]
  cens_df <- data.frame(time = sf$time, surv = sf$surv, group = grp,
                        n.censor = sf$n.censor)
  cens_df <- cens_df[cens_df$n.censor > 0, ]

  pal <- c(Low = "#14517C", High = "#D8383A")
  breaks_x <- as.numeric(strsplit(p$x_breaks, ",")[[1]])

  g <- ggplot(step_df, aes(x = time, y = surv, colour = group)) +
    geom_step(linewidth = 0.8) +
    geom_point(data = cens_df, aes(x = time, y = surv, colour = group),
               shape = 3, size = 1.8, show.legend = TRUE) +
    scale_colour_manual(values = pal, labels = legend_labels,
                        name = "Strata", drop = FALSE) +
    scale_x_continuous(breaks = breaks_x,
                       expand = expansion(mult = c(0.02, 0.03))) +
    scale_y_continuous(breaks = seq(0, 1, 0.25),
                       expand = expansion(mult = c(0.02, 0.02))) +
    coord_cartesian(xlim = c(0, p$x_limit), ylim = c(0, 1), clip = "off") +
    labs(x = "Time (Days)", y = p$ylab,
         title = paste("TTLL12 Expression in", p$cohort)) +
    annotate("text",
             x = 0.015 * p$x_limit, y = 0.04,
             hjust = 0, vjust = 0,
             label = stat_label,
             size = 4.3, colour = "black") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(size = 12, hjust = 0.5),
      plot.title.position = "plot",
      legend.position = "top",
      legend.title = element_text(size = 11),
      legend.text = element_text(size = 11),
      legend.key.width = unit(1.2, "lines"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 11)
    )

  base <- file.path(fig_dir, paste0("survival_ttll12_", p$id))
  ggsave(paste0(base, ".pdf"), g, width = 6.0, height = 5.2)
  ggsave(paste0(base, ".png"), g, width = 6.0, height = 5.2, dpi = 300)
  message(p$id, ": ", stat_label)
}

message("Wrote 5 individual survival figures (PDF + PNG).")
