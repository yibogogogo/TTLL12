#!/usr/bin/env Rscript
# Sensitivity: adjusted survival models for new WBM/deconvolution scores in the
# 326 baseline paired patients. Models adjust for plasma-cell content, ISS,
# age, sex, site, and optionally baseline TTLL12.
#
# Output: results/tables/deep_survival_adjusted_new.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages(library(survival))

cur <- file.path(root, "data", "curated")
out <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

read_scores <- function(file) {
  d <- read.delim(file.path(cur, file), check.names = FALSE, stringsAsFactors = FALSE)
  m <- data.matrix(d[, -1, drop = FALSE]); rownames(m) <- d$sample_id; m
}
align_mat <- function(mat, ids) {
  om <- matrix(NA_real_, nrow = length(ids), ncol = ncol(mat),
               dimnames = list(ids, colnames(mat)))
  common <- intersect(ids, rownames(mat))
  om[common, ] <- mat[common, , drop = FALSE]
  om
}
base <- read.delim(file.path(cur, "wbm_baseline_samples.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
pairs <- read.delim(file.path(cur, "immune_baseline_pairs.tsv"),
                    check.names = FALSE, stringsAsFactors = FALSE)
cd <- read.delim(file.path(cur, "cd138_programs_z.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
paired <- base[base$sample_id %in% pairs$BM_geo_accession, ]
paired$PC_geo_accession <- pairs$PC_geo_accession[match(paired$sample_id, pairs$BM_geo_accession)]
paired$TTLL12_z <- cd$TTLL12_z[match(paired$PC_geo_accession, cd$sample_id)]
paired$iss_f <- factor(paired$iss, levels = c("I", "II", "III"))
paired$gender_f <- factor(paired$gender)
paired$site_f <- factor(paired$site)

m_prog <- read_scores("wbm_program_scores_z.tsv")
m_mcp <- read_scores("wbm_mcpcounter_z.tsv")
m_xcell <- read_scores("wbm_xcell_z.tsv")
m_epic <- read_scores("wbm_epic_z.tsv")
m_quan <- read_scores("wbm_quantiseq_z.tsv")
m_28 <- read_scores("wbm_scores28_ssgsea_z.tsv")
m_29 <- read_scores("wbm_scores29_ssgsea_z.tsv")
cib <- read.delim(file.path(cur, "wbm_cibersort_scores.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
cib_mat <- data.matrix(cib[, 1:22, drop = FALSE]); rownames(cib_mat) <- cib$sample_id
methods <- list(
  WBM_program = align_mat(m_prog, paired$sample_id),
  MCPcounter = align_mat(m_mcp, paired$sample_id),
  xCell = align_mat(m_xcell, paired$sample_id),
  EPIC = align_mat(m_epic, paired$sample_id),
  quanTIseq = align_mat(m_quan, paired$sample_id),
  CIBERSORT = align_mat(cib_mat, paired$sample_id),
  marker28_ssGSEA = align_mat(m_28, paired$sample_id),
  marker29_ssGSEA = align_mat(m_29, paired$sample_id)
)

fit_cox <- function(time, event, score, covars, dat) {
  df <- data.frame(time = time, event = event, score = as.numeric(scale(score)))
  df <- cbind(df, dat[, covars, drop = FALSE])
  ok <- complete.cases(df) & is.finite(df$time) & is.finite(df$event)
  if (sum(ok) < 50 || length(unique(df$score[ok])) < 2) return(NULL)
  fit <- tryCatch(coxph(Surv(time, event) ~ ., data = df[ok, ]),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  s <- summary(fit)
  data.frame(n = s$n, events = sum(df$event[ok]),
             HR = s$conf.int["score", 1],
             lower = s$conf.int["score", 3],
             upper = s$conf.int["score", 4],
             p = s$coefficients["score", 5],
             stringsAsFactors = FALSE)
}
models <- list(
  plus_pc_ISS_age_sex_site = c("pcscore", "iss_f", "age", "gender_f", "site_f"),
  plus_pc_ISS_age_sex_site_TTLL12 = c("pcscore", "TTLL12_z", "iss_f", "age", "gender_f", "site_f")
)
rows <- list()
for (meth in names(methods)) {
  mat <- methods[[meth]]
  for (ft in colnames(mat)) {
    for (ep in c("OS", "PFS")) {
      tm <- if (ep == "OS") paired$os_time else paired$pfs_time
      ev <- if (ep == "OS") paired$os_event else paired$pfs_event
      for (mdl in names(models)) {
        res <- fit_cox(tm, ev, mat[, ft], models[[mdl]], paired)
        if (is.null(res)) next
        rows[[length(rows) + 1]] <- cbind(
          data.frame(method = meth, feature = ft, endpoint = ep, model = mdl,
                     stringsAsFactors = FALSE), res)
      }
    }
  }
}
ans <- do.call(rbind, rows)
ans$fdr <- ave(ans$p, ans$method, ans$endpoint, ans$model,
               FUN = function(p) { r <- rep(NA_real_, length(p)); ok <- !is.na(p); r[ok] <- p.adjust(p[ok], "BH"); r })
ans <- ans[order(ans$p), ]
write.table(ans, file.path(out, "deep_survival_adjusted_new.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("Adjusted survival rows: ", nrow(ans))
