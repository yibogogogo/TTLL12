#!/usr/bin/env Rscript
# Prepare curated TTLL12 survival datasets and optimal cutpoint groups.
#
# The grouping follows the original analysis: survminer::surv_cutpoint()
# is a wrapper around maxstat::maxstat.test(smethod = "LogRank",
# pmethod = "none", minprop = 0.1, maxprop = 0.9). Low = expression <=
# cutpoint, High = expression > cutpoint.
#
# Inputs (local, not committed; set TTLL12_SURVIVAL_DIR):
#   data_OS_136337.Rdata, data_PFS_136337.Rdata,
#   data24080_survival.Rdata, data24080efs.Rdata, data_OS_mmrf.Rdata
#
# Outputs (curated, committed):
#   data/curated/survival_ttll12_*.tsv
#   results/tables/survival_ttll12_summary.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(survival)
  library(maxstat)
})

raw_dir <- Sys.getenv("TTLL12_SURVIVAL_DIR", file.path(root, "data", "raw", "survival"))
curated_dir <- file.path(root, "data", "curated")
tab_dir <- file.path(root, "results", "tables")
dir.create(curated_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

panels <- data.frame(
  id       = c("gse136337_pfs", "gse24080_efs", "gse24080_os",
               "gse136337_os", "mmrf_os"),
  cohort   = c("GSE136337", "GSE24080", "GSE24080",
               "GSE136337", "MMRF"),
  endpoint = c("PFS", "EFS", "OS", "OS", "OS"),
  file     = c("data_PFS_136337.Rdata", "data24080efs.Rdata",
               "data24080_survival.Rdata", "data_OS_136337.Rdata",
               "data_OS_mmrf.Rdata"),
  object   = c("data_PFS_136337", "data24080_forest",
               "data24080_survival", "data_OS_136337",
               "data_OS_mmrf"),
  time_col = c("OS.time", "EFS.days.", "OS.time", "OS.time", "OS.time"),
  event_col= c("OS", "EFS.censor", "OS", "OS", "OS"),
  id_col   = c("ID", "ID", "ID", "ID", "sample"),
  ylab     = c("Progression-Free Survival", "Event-Free Survival",
               "Overall Survival", "Overall Survival", "Overall Survival"),
  stringsAsFactors = FALSE
)

summ <- list()
for (i in seq_len(nrow(panels))) {
  p <- panels[i, ]
  f <- file.path(raw_dir, p$file)
  if (!file.exists(f)) stop("Survival input file not found: ", f)
  e <- new.env()
  load(f, envir = e)
  d <- e[[p$object]]
  stopifnot(all(c(p$time_col, p$event_col, "TTLL12", p$id_col) %in% colnames(d)))

  dd <- data.frame(
    sample_id   = as.character(d[[p$id_col]]),
    time        = as.numeric(d[[p$time_col]]),
    event       = as.numeric(d[[p$event_col]]),
    ttll12_expr = as.numeric(d$TTLL12),
    stringsAsFactors = FALSE
  )
  stopifnot(!anyDuplicated(dd$sample_id))

  ms <- maxstat.test(
    Surv(time, event) ~ ttll12_expr,
    data = dd, smethod = "LogRank", pmethod = "none",
    minprop = 0.1, maxprop = 0.9
  )
  cutoff <- as.numeric(ms$estimate)
  dd$group <- factor(ifelse(dd$ttll12_expr > cutoff, "High", "Low"),
                     levels = c("Low", "High"))

  ok <- complete.cases(dd$time, dd$event, dd$ttll12_expr)
  fit <- survdiff(Surv(time, event) ~ group, data = dd[ok, ])
  cox <- coxph(Surv(time, event) ~ group, data = dd[ok, ])
  cs <- summary(cox)
  p_lr <- 1 - pchisq(fit$chisq, df = 1)

  out_file <- file.path(curated_dir, paste0("survival_ttll12_", p$id, ".tsv"))
  write.table(dd, out_file, sep = "\t", quote = FALSE, row.names = FALSE)

  summ[[i]] <- data.frame(
    id = p$id, cohort = p$cohort, endpoint = p$endpoint,
    cutoff = cutoff,
    n_total = nrow(dd),
    n_low = sum(dd$group == "Low"),
    n_high = sum(dd$group == "High"),
    events = sum(dd$event, na.rm = TRUE),
    time_min = min(dd$time, na.rm = TRUE),
    time_max = max(dd$time, na.rm = TRUE),
    low_median = median(dd$ttll12_expr[dd$group == "Low"], na.rm = TRUE),
    high_median = median(dd$ttll12_expr[dd$group == "High"], na.rm = TRUE),
    logrank_p = p_lr,
    HR = unname(cs$conf.int[1, "exp(coef)"]),
    HR_low = unname(cs$conf.int[1, "lower .95"]),
    HR_high = unname(cs$conf.int[1, "upper .95"]),
    stringsAsFactors = FALSE
  )
  message(sprintf("%s: cutoff=%.5f, Low=%d, High=%d, p=%.4g, HR=%.2f (%.2f-%.2f)",
                  p$id, cutoff, sum(dd$group == "Low"), sum(dd$group == "High"),
                  p_lr, cs$conf.int[1, "exp(coef)"],
                  cs$conf.int[1, "lower .95"], cs$conf.int[1, "upper .95"]))
}

summ <- do.call(rbind, summ)
write.table(summ, file.path(tab_dir, "survival_ttll12_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("Wrote curated survival datasets and summary table.")
