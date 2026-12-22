#!/usr/bin/env Rscript
# Direction 3: baseline TTLL12 and post-treatment WBM microenvironment recovery.
# Primary: within-patient change-score models (post - baseline) for B/C/F/H,
# adjusted for baseline score, age, sex, ISS, site, treatment protocol.
# Sensitivity: mixed model with random patient intercept (nlme::lme) for WBM programs.
#
# Outputs (results/tables/):
#   deep_longitudinal_ttll12.tsv
#   deep_longitudinal_changes.tsv
#   deep_longitudinal_lme.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages({
  library(Biobase)
  library(nlme)
})

cur <- file.path(root, "data", "curated")
out <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw_immune <- Sys.getenv("TTLL12_IMMUNE_DIR", file.path(root, "data", "raw", "immune"))

w <- read.delim(file.path(cur, "wbm_extended_samples.tsv"),
                check.names = FALSE, stringsAsFactors = FALSE)
w$patient_id <- trimws(as.character(w$patient_id))
# add protocol from raw pData
e <- new.env(); suppressWarnings(load(file.path(raw_immune, ".RData"), envir = e))
pd <- pData(e$gset)
getcol <- function(df, nm) {
  cand <- c(paste0(nm, ":ch1"), nm)
  for (cc in cand) if (cc %in% colnames(df)) return(as.character(df[[cc]]))
  i <- grep(paste0("^", nm, "[:.]"), colnames(df))
  if (!length(i)) i <- grep(nm, colnames(df), fixed = TRUE)
  if (!length(i)) return(rep(NA_character_, nrow(df)))
  as.character(df[[i[1]]])
}
w$protocol <- getcol(pd, "descprotocol")[match(w$sample_id, pd$geo_accession)]

read_scores <- function(file) {
  d <- read.delim(file.path(cur, file), check.names = FALSE, stringsAsFactors = FALSE)
  m <- data.matrix(d[, -1, drop = FALSE]); rownames(m) <- d$sample_id; m
}
align_mat <- function(mat, ids) {
  outm <- matrix(NA_real_, nrow = length(ids), ncol = ncol(mat),
                 dimnames = list(ids, colnames(mat)))
  common <- intersect(ids, rownames(mat))
  outm[common, ] <- mat[common, , drop = FALSE]
  outm
}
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
method_mats <- list(
  WBM_program = align_mat(m_prog, w$sample_id),
  MCPcounter = align_mat(m_mcp, w$sample_id),
  xCell = align_mat(m_xcell, w$sample_id),
  EPIC = align_mat(m_epic, w$sample_id),
  quanTIseq = align_mat(m_quan, w$sample_id),
  CIBERSORT = align_mat(cib_mat, w$sample_id),
  marker28_ssGSEA = align_mat(m_28, w$sample_id),
  signature29_ssGSEA = align_mat(m_29, w$sample_id)
)

# baseline paired patients with baseline TTLL12
base_df <- w[w$pointgroup == "A_BeforeTreatment" & !is.na(w$baseline_TTLL12), ]
base_df <- base_df[!duplicated(base_df$patient_id), ]
# continuous TTLL12 z over the 326 baseline patients
base_df$tt_z <- as.numeric(scale(base_df$baseline_TTLL12))
stopifnot(nrow(base_df) == 326L)
# post samples belonging to these baseline patients, grouping by patient x timepoint
post <- w[w$pointgroup != "A_BeforeTreatment" & w$patient_id %in% base_df$patient_id, ]
post <- post[!is.na(post$baseline_TTLL12), ]
timepoints <- c("B_PostTreatmentPreTransplant",
                "C_PostTransplantPreConsolidation",
                "F_PostConsolidationPreMaintenance",
                "H_PostStartMaintenance",
                "D_PostTransplantPreMaintenance",
                "E_PostTransplantNoMaintenance",
                "G_PostConsolidationNoMaintenance")
post <- post[post$pointgroup %in% timepoints, ]
# collapse replicate samples per patient/timepoint (if any)
post_key <- paste(post$patient_id, post$pointgroup, sep = "||")
post <- post[!duplicated(post_key), ] # keep first; check duplicates below
cat("baseline patients:", nrow(base_df), " post samples:", nrow(post), "\n")
cat("timepoint sample counts:", paste(names(table(post$pointgroup)), table(post$pointgroup), collapse = "; "), "\n")

# feature-level change-score models
res <- list(); chg <- list()
for (meth in names(method_mats)) {
  mat <- method_mats[[meth]]
  # baseline score per patient
  bscore <- mat[base_df$sample_id, , drop = FALSE]
  for (ft in colnames(mat)) {
    # baseline change table for all timepoints
    for (tp in timepoints) {
      pst <- post[post$pointgroup == tp, ]
      if (nrow(pst) < 10) next
      # need baseline score by patient: match sample order
      b <- mat[base_df$sample_id, ft][match(pst$patient_id, base_df$patient_id)]
      # but pair IDs: ensure patient_id matched; using sample_id direct maybe simpler
      bs <- mat[base_df$sample_id, ft][match(pst$patient_id, base_df$patient_id)]
      pp <- mat[pst$sample_id, ft]
      delta <- pp - bs
      df <- data.frame(patient_id = pst$patient_id, delta = delta, baseline_score = bs,
                       tt_z = base_df$tt_z[match(pst$patient_id, base_df$patient_id)],
                       age = base_df$age[match(pst$patient_id, base_df$patient_id)],
                       gender = factor(base_df$gender[match(pst$patient_id, base_df$patient_id)]),
                       iss = factor(base_df$iss[match(pst$patient_id, base_df$patient_id)]),
                       site = factor(base_df$site[match(pst$patient_id, base_df$patient_id)]),
                       protocol = factor(base_df$protocol[match(pst$patient_id, base_df$patient_id)]),
                       stringsAsFactors = FALSE)
      df <- df[is.finite(df$delta) & is.finite(df$baseline_score) & is.finite(df$tt_z), ]
      if (nrow(df) < 10) next
      fit <- tryCatch(lm(delta ~ tt_z + baseline_score + age + gender + iss + site + protocol,
                         data = df), error = function(e) NULL)
      if (is.null(fit) || !"tt_z" %in% rownames(summary(fit)$coefficients)) next
      sm <- summary(fit)$coefficients
      # group model
      df$tt_group <- factor(ifelse(df$tt_z > 0, "High", "Low"), levels = c("Low", "High"))
      fitg <- tryCatch(lm(delta ~ tt_group + baseline_score + age + gender + iss + site + protocol,
                          data = df), error = function(e) NULL)
      bg <- if (!is.null(fitg) && "tt_groupHigh" %in% rownames(summary(fitg)$coefficients)) {
        c(coef = summary(fitg)$coefficients["tt_groupHigh", 1],
          p = summary(fitg)$coefficients["tt_groupHigh", 4])
      } else c(coef = NA_real_, p = NA_real_)
      res[[length(res) + 1]] <- data.frame(
        method = meth, feature = ft, timepoint = tp, n = nrow(df),
        beta_ttll12 = sm["tt_z", 1], se_ttll12 = sm["tt_z", 2],
        p_ttll12 = sm["tt_z", 4], beta_group = bg["coef"], p_group = bg["p"],
        stringsAsFactors = FALSE)
      # simple paired change test
      wtest <- tryCatch(suppressWarnings(wilcox.test(delta, mu = 0, exact = FALSE)$p.value),
                        error = function(e) NA_real_)
      chg[[length(chg) + 1]] <- data.frame(
        method = meth, feature = ft, timepoint = tp, n = nrow(df),
        median_delta = median(df$delta), p_change = wtest,
        stringsAsFactors = FALSE)
    }
  }
}
res <- do.call(rbind, res)
res$fdr <- ave(res$p_ttll12, res$method, res$timepoint,
               FUN = function(p) { r <- rep(NA_real_, length(p)); ok <- !is.na(p); r[ok] <- p.adjust(p[ok], "BH"); r })
res <- res[order(res$p_ttll12), ]
write.table(res, file.path(out, "deep_longitudinal_ttll12.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
chg <- do.call(rbind, chg)
chg$fdr <- ave(chg$p_change, chg$method, chg$timepoint,
               FUN = function(p) { r <- rep(NA_real_, length(p)); ok <- !is.na(p); r[ok] <- p.adjust(p[ok], "BH"); r })
chg <- chg[order(chg$p_change), ]
write.table(chg, file.path(out, "deep_longitudinal_changes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- mixed model sensitivity for WBM programs ----
# score ~ tt_z * timepoint + covariates, random intercept patient
# use only A,B,C,F,H to reduce sparse levels
lme_tp <- c("A_BeforeTreatment", "B_PostTreatmentPreTransplant",
            "C_PostTransplantPreConsolidation", "F_PostConsolidationPreMaintenance",
            "H_PostStartMaintenance")
dat_lme <- w[w$pointgroup %in% lme_tp & !is.na(w$baseline_TTLL12) &
             w$patient_id %in% base_df$patient_id, ]
dat_lme$tt_z <- base_df$tt_z[match(dat_lme$patient_id, base_df$patient_id)]
dat_lme$timepoint <- factor(dat_lme$pointgroup, levels = lme_tp)
dat_lme$patient_id <- factor(dat_lme$patient_id)
dat_lme$iss <- factor(dat_lme$iss)
dat_lme$gender <- factor(dat_lme$gender)
dat_lme$site <- factor(dat_lme$site)
dat_lme$protocol <- factor(dat_lme$protocol)
lme_rows <- list()
for (ft in colnames(method_mats$WBM_program)) {
  dat_lme$score <- method_mats$WBM_program[dat_lme$sample_id, ft]
  fit <- tryCatch(lme(score ~ tt_z * timepoint + age + gender + iss + site + protocol,
                      random = ~1 | patient_id, data = dat_lme,
                      method = "ML", na.action = na.omit,
                      control = lmeControl(opt = "optim")), error = function(e) NULL)
  if (is.null(fit)) next
  tb <- summary(fit)$tTable
  idx <- grep("^tt_z:timepoint", rownames(tb))
  if (!length(idx)) next
  for (ii in idx) {
    lme_rows[[length(lme_rows) + 1]] <- data.frame(
      feature = ft, term = rownames(tb)[ii], beta = tb[ii, 1],
      se = tb[ii, 2], df = tb[ii, 3], p = tb[ii, 5], stringsAsFactors = FALSE)
  }
}
if (length(lme_rows)) {
  lme_df <- do.call(rbind, lme_rows)
  lme_df$fdr <- p.adjust(lme_df$p, "BH")
  lme_df <- lme_df[order(lme_df$p), ]
  write.table(lme_df, file.path(out, "deep_longitudinal_lme.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
message("Longitudinal analysis written. Rows: ", nrow(res), "; LME rows: ",
        if (length(lme_rows)) nrow(do.call(rbind, lme_rows)) else 0)
