#!/usr/bin/env Rscript
# Broad WBM microenvironment analysis and cross-validation.
#
# Reads curated scores from data/curated/wbm_* (created by script 23).
# Primary cross-sectional set: baseline WBM (A_BeforeTreatment, n=354).
# TTLL12 High/Low and CIBERSORT are available in the 326 paired baseline
# subset (GSE136337 CD138+ / GSE136324 WBM).
#
# Outputs (results/tables/):
#   wbm_assoc_plasma.tsv
#   wbm_assoc_clinical.tsv
#   wbm_cox_univariate.tsv
#   wbm_type17_models.tsv
#   wbm_type17_validation.tsv
#   wbm_type17_correlations.tsv
#   wbm_type17_leaveoneout.tsv
#   wbm_longitudinal_A_to_B.tsv
#   wbm_longitudinal_pc.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages(library(survival))

cur <- file.path(root, "data", "curated")
out <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

read_scores <- function(file) {
  d <- read.delim(file.path(cur, file), check.names = FALSE,
                  stringsAsFactors = FALSE)
  m <- data.matrix(d[, -1, drop = FALSE])
  rownames(m) <- d$sample_id
  m
}
pd <- read.delim(file.path(cur, "wbm_samples.tsv"), check.names = FALSE,
                 stringsAsFactors = FALSE)
base <- read.delim(file.path(cur, "wbm_baseline_samples.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
s28ss <- read_scores("wbm_scores28_ssgsea_z.tsv")
s28z <- read_scores("wbm_scores28_meanz_z.tsv")
s28rank <- read_scores("wbm_scores28_rankmean_z.tsv")
s29ss <- read_scores("wbm_scores29_ssgsea_z.tsv")
s29z <- read_scores("wbm_scores29_meanz_z.tsv")
cib <- read.delim(file.path(cur, "wbm_cibersort_scores.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
cib_mat <- data.matrix(cib[, 1:22, drop = FALSE])
rownames(cib_mat) <- cib$sample_id
# Baseline has 354 samples; CIBERSORT exists for 326 paired samples.
align_mat <- function(mat, ids) {
  out <- matrix(NA_real_, nrow = length(ids), ncol = ncol(mat),
                dimnames = list(ids, colnames(mat)))
  common <- intersect(ids, rownames(mat))
  out[common, ] <- mat[common, , drop = FALSE]
  out
}
cib_base_mat <- align_mat(cib_mat, base$sample_id)

# make baseline row order consistent and add convenient factor variables
stopifnot(identical(base$sample_id, rownames(s28ss)[match(base$sample_id, rownames(s28ss))]))
base$TTLL12_group <- factor(base$TTLL12_group, levels = c("Low", "High"))
base$gep_bin <- factor(ifelse(base$gep_highrisk == "TRUE", "High",
                              ifelse(base$gep_highrisk == "FALSE", "Low", NA)),
                       levels = c("Low", "High"))
base$iss_f <- factor(base$iss, levels = c("I", "II", "III"))
base$gender_f <- factor(base$gender)
base$site_f <- factor(base$site)
base$cluster_f <- factor(base$tc_cluster)

lymph_names <- intersect(c(
  "Activated CD8 T cell", "Central memory CD8 T cell",
  "Effector memeory CD8 T cell", "Activated CD4 T cell",
  "Central memory CD4 T cell", "Effector memeory CD4 T cell",
  "T follicular helper cell", "Gamma delta T cell", "Type 1 T helper cell",
  "Type 17 T helper cell", "Type 2 T helper cell", "Regulatory T cell",
  "Activated B cell", "Immature  B cell", "Memory B cell",
  "Natural killer cell", "CD56bright natural killer cell",
  "CD56dim natural killer cell", "Natural killer T cell"), colnames(s28ss))
myeloid_names <- intersect(c(
  "Myeloid derived suppressor cell", "Activated dendritic cell",
  "Plasmacytoid dendritic cell", "Immature dendritic cell", "Macrophage",
  "Eosinophil", "Mast cell", "Monocyte", "Neutrophil"), colnames(s28ss))
base$myeloid <- rowMeans(s28ss[base$sample_id, myeloid_names, drop = FALSE])
base$lymphoid <- rowMeans(s28ss[base$sample_id, lymph_names, drop = FALSE])

add_fdr <- function(p) {
  r <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  if (any(ok)) r[ok] <- p.adjust(p[ok], "BH")
  r
}

test_group <- function(v, g) {
  ok <- !is.na(v) & !is.na(g)
  if (sum(ok) < 10 || length(unique(as.character(g[ok]))) < 2) return(NA_real_)
  gg <- factor(as.character(g[ok]))
  lv <- levels(gg)
  if (length(lv) == 2) {
    suppressWarnings(wilcox.test(v[ok][gg == lv[1]], v[ok][gg == lv[2]])$p.value)
  } else {
    suppressWarnings(kruskal.test(v[ok], gg)$p.value)
  }
}

cox_metrics <- function(time, event, score, covars = NULL, dat = NULL) {
  df <- data.frame(time = time, event = event,
                   score = as.numeric(scale(score)))
  if (!is.null(covars)) df <- cbind(df, dat[, covars, drop = FALSE])
  ok <- complete.cases(df) & is.finite(df$time) & is.finite(df$event) &
    is.finite(df$score)
  if (sum(ok) < 20 || length(unique(df$score[ok])) < 2) {
    return(c(n = sum(ok), events = sum(df$event[ok]), HR = NA_real_,
             lower = NA_real_, upper = NA_real_, p = NA_real_))
  }
  fit <- tryCatch(coxph(Surv(time, event) ~ ., data = df[ok, ]),
                  error = function(e) NULL)
  if (is.null(fit)) {
    return(c(n = sum(ok), events = sum(df$event[ok]), HR = NA_real_,
             lower = NA_real_, upper = NA_real_, p = NA_real_))
  }
  s <- summary(fit)
  co <- s$coefficients["score", ]; ci <- s$conf.int["score", ]
  c(n = sum(ok), events = sum(df$event[ok]), HR = unname(ci[1]),
    lower = unname(ci[3]), upper = unname(ci[4]),
    p = unname(co["Pr(>|z|)"]))
}

# ---- 1. plasma-cell content associations ----
plasma <- do.call(rbind, lapply(c("pcscore", "pcflow", "pc_combest"), function(meas) {
  do.call(rbind, lapply(c("s28_ssGSEA", "s29_ssGSEA", "s28_mean_z",
                          "s29_mean_z", "CIBERSORT"), function(meth) {
    mat <- switch(meth,
      s28_ssGSEA = s28ss[base$sample_id, , drop = FALSE],
      s29_ssGSEA = s29ss[base$sample_id, , drop = FALSE],
      s28_mean_z = s28z[base$sample_id, , drop = FALSE],
      s29_mean_z = s29z[base$sample_id, , drop = FALSE],
      CIBERSORT = cib_base_mat)
    val <- base[[meas]]
    do.call(rbind, lapply(colnames(mat), function(ft) {
      x <- mat[, ft]; ok <- !is.na(x) & !is.na(val)
      rho <- NA_real_; p <- NA_real_
      if (sum(ok) >= 10 && length(unique(x[ok])) > 1) {
        ct <- suppressWarnings(cor.test(x[ok], val[ok], method = "spearman"))
        rho <- unname(ct$estimate); p <- ct$p.value
      }
      data.frame(method = meth, feature = ft, measure = meas,
                 n = sum(ok), rho = rho, p = p, stringsAsFactors = FALSE)
    }))
  }))
}))
plasma$fdr <- ave(plasma$p, plasma$method, plasma$measure,
                  FUN = add_fdr)
write.table(plasma, file.path(out, "wbm_assoc_plasma.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 2. clinical/technical associations in baseline ----
clin <- do.call(rbind, lapply(c("TTLL12_group", "iss_f", "gep_bin",
                                "cluster_f", "site_f", "batch"), function(ep) {
  do.call(rbind, lapply(c("s28_ssGSEA", "s29_ssGSEA", "s28_mean_z",
                          "s29_mean_z", "CIBERSORT"), function(meth) {
    mat <- switch(meth,
      s28_ssGSEA = s28ss[base$sample_id, , drop = FALSE],
      s29_ssGSEA = s29ss[base$sample_id, , drop = FALSE],
      s28_mean_z = s28z[base$sample_id, , drop = FALSE],
      s29_mean_z = s29z[base$sample_id, , drop = FALSE],
      CIBERSORT = cib_base_mat)
    g <- base[[ep]]
    do.call(rbind, lapply(colnames(mat), function(ft) {
      x <- mat[, ft]; ok <- !is.na(x) & !is.na(g)
      data.frame(method = meth, endpoint = ep, feature = ft,
                 n = sum(ok), p = test_group(x, g),
                 stringsAsFactors = FALSE)
    }))
  }))
}))
clin$test <- ifelse(clin$endpoint %in% c("TTLL12_group", "gep_bin", "site_f"),
                    "Wilcoxon", "Kruskal-Wallis")
clin$fdr <- ave(clin$p, clin$method, clin$endpoint, FUN = add_fdr)
write.table(clin, file.path(out, "wbm_assoc_clinical.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 3. univariate Cox for all features / methods / endpoints ----
methods <- list(
  s28_ssGSEA = s28ss[base$sample_id, , drop = FALSE],
  s28_mean_z = s28z[base$sample_id, , drop = FALSE],
  s28_rankmean = s28rank[base$sample_id, , drop = FALSE],
  s29_ssGSEA = s29ss[base$sample_id, , drop = FALSE],
  s29_mean_z = s29z[base$sample_id, , drop = FALSE],
  CIBERSORT = cib_base_mat
)
cox_all <- do.call(rbind, lapply(names(methods), function(meth) {
  mat <- methods[[meth]]
  do.call(rbind, lapply(c("OS", "PFS"), function(ep) {
    tm <- if (ep == "OS") base$os_time else base$pfs_time
    ev <- if (ep == "OS") base$os_event else base$pfs_event
    d <- do.call(rbind, lapply(colnames(mat), function(ft) {
      cm <- cox_metrics(tm, ev, mat[, ft])
      data.frame(method = meth, endpoint = ep, feature = ft,
                 n = cm["n"], events = cm["events"], HR = cm["HR"],
                 lower = cm["lower"], upper = cm["upper"],
                 p = cm["p"], stringsAsFactors = FALSE)
    }))
    d$fdr <- add_fdr(d$p)
    d
  }))
}))
cox_all$n <- as.integer(cox_all$n)
cox_all$events <- as.integer(cox_all$events)
write.table(cox_all, file.path(out, "wbm_cox_univariate.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 4. Type17 detailed validation ----
T17ss <- s28ss[base$sample_id, "Type 17 T helper cell"]
T17z <- s28z[base$sample_id, "Type 17 T helper cell"]
T17rank <- s28rank[base$sample_id, "Type 17 T helper cell"]
t17_methods <- list(ssGSEA = T17ss, mean_z = T17z, rankmean = T17rank)
models <- list(
  unadjusted = character(0),
  plus_pcscore = "pcscore",
  plus_pcscore_ISS_age_sex_site = c("pcscore", "iss_f", "age", "gender_f", "site_f"),
  plus_flowPC_ISS_age_sex_site = c("pcflow", "iss_f", "age", "gender_f", "site_f"),
  plus_GEP_ISS_pcscore_age_sex_site = c("gep_bin", "iss_f", "pcscore", "age", "gender_f", "site_f"),
  plus_myeloid_lymphoid = c("myeloid", "lymphoid")
)
type17_models <- do.call(rbind, lapply(c("OS", "PFS"), function(ep) {
  tm <- if (ep == "OS") base$os_time else base$pfs_time
  ev <- if (ep == "OS") base$os_event else base$pfs_event
  do.call(rbind, lapply(names(t17_methods), function(meth) {
    sc <- t17_methods[[meth]]
    do.call(rbind, lapply(names(models), function(md) {
      cm <- cox_metrics(tm, ev, sc, models[[md]], base)
      data.frame(method = meth, endpoint = ep, model = md,
                 n = cm["n"], events = cm["events"], HR = cm["HR"],
                 lower = cm["lower"], upper = cm["upper"], p = cm["p"],
                 stringsAsFactors = FALSE)
    }))
  }))
}))
type17_models$n <- as.integer(type17_models$n)
type17_models$events <- as.integer(type17_models$events)
write.table(type17_models, file.path(out, "wbm_type17_models.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# validation summary rows
val_rows <- list()
add_val <- function(section, metric, method, endpoint, value, note = "") {
  val_rows[[length(val_rows) + 1]] <<- data.frame(
    section = section, metric = metric, method = method,
    endpoint = endpoint, value = as.character(value), note = note,
    stringsAsFactors = FALSE)
}
# clinical association p-values
for (ep in c("TTLL12_group", "iss_f", "gep_bin", "cluster_f", "site_f")) {
  p <- test_group(T17ss, base[[ep]])
  add_val("clinical_association", "p", "ssGSEA", ep, signif(p, 4))
}
# site-stratified and interaction
fmt_cox <- function(cm) paste(round(cm["HR"], 3), signif(cm["p"], 3), sep = "/")
add_val("site", "MIRT_OS_HR", "ssGSEA", "OS",
        fmt_cox(cox_metrics(base$os_time[base$site == "MIRT"],
                            base$os_event[base$site == "MIRT"],
                            T17ss[base$site == "MIRT"])), "HR/p")
add_val("site", "Signal_OS_HR", "ssGSEA", "OS",
        fmt_cox(cox_metrics(base$os_time[base$site == "Signal Genetics"],
                            base$os_event[base$site == "Signal Genetics"],
                            T17ss[base$site == "Signal Genetics"])), "HR/p")
add_val("site", "MIRT_PFS_HR", "ssGSEA", "PFS",
        fmt_cox(cox_metrics(base$pfs_time[base$site == "MIRT"],
                            base$pfs_event[base$site == "MIRT"],
                            T17ss[base$site == "MIRT"])), "HR/p")
add_val("site", "Signal_PFS_HR", "ssGSEA", "PFS",
        fmt_cox(cox_metrics(base$pfs_time[base$site == "Signal Genetics"],
                            base$pfs_event[base$site == "Signal Genetics"],
                            T17ss[base$site == "Signal Genetics"])), "HR/p")
for (ep in c("OS", "PFS")) {
  tm <- if (ep == "OS") base$os_time else base$pfs_time
  ev <- if (ep == "OS") base$os_event else base$pfs_event
  df <- data.frame(time = tm, event = ev, score = as.numeric(scale(T17ss)),
                   site = base$site_f)
  fit <- coxph(Surv(time, event) ~ score * site, data = df)
  s <- summary(fit)
  p_int <- s$coefficients[grep(":", rownames(s$coefficients)), "Pr(>|z|)"][1]
  add_val("site", "interaction_p", "ssGSEA", ep, signif(p_int, 4))
}
# split-half validation (200 splits, stratified by site and event)
set.seed(42)
for (meth in names(t17_methods)) for (ep in c("OS", "PFS")) {
  tm <- if (ep == "OS") base$os_time else base$pfs_time
  ev <- if (ep == "OS") base$os_event else base$pfs_event
  sc <- t17_methods[[meth]]
  hrs <- c(); pv <- c(); conv <- 0; both <- 0
  for (i in 1:200) {
    idx_test <- unlist(lapply(split(seq_len(nrow(base)),
                                   list(base$site, ev)),
                              function(ii) sample(ii, size = floor(length(ii) / 2))))
    idx_train <- setdiff(seq_len(nrow(base)), idx_test)
    f1 <- cox_metrics(tm[idx_train], ev[idx_train], sc[idx_train])
    f2 <- cox_metrics(tm[idx_test], ev[idx_test], sc[idx_test])
    if (is.finite(f1["HR"]) && is.finite(f2["HR"])) {
      hrs <- c(hrs, f1["HR"]); pv <- c(pv, f2["p"])
      if (sign(log(f1["HR"])) == sign(log(f2["HR"]))) conv <- conv + 1
      if (f1["p"] < 0.05 && f2["p"] < 0.05) both <- both + 1
    }
  }
  add_val("split_half", "median_train_HR", meth, ep, round(median(hrs), 3))
  add_val("split_half", "direction_concordant_pct", meth, ep,
          round(100 * conv / length(hrs), 1))
  add_val("split_half", "both_p_lt_0.05_pct", meth, ep,
          round(100 * both / length(hrs), 1))
  add_val("split_half", "median_test_p", meth, ep, signif(median(pv), 3))
}
# bootstrap adjusted HR (ssGSEA, adjusted pcscore+ISS+age+sex+site)
for (ep in c("OS", "PFS")) {
  tm <- if (ep == "OS") base$os_time else base$pfs_time
  ev <- if (ep == "OS") base$os_event else base$pfs_event
  hrs <- c(); set.seed(123)
  for (i in 1:200) {
    idx <- sample(nrow(base), nrow(base), replace = TRUE)
    df <- data.frame(time = tm[idx], event = ev[idx],
                     score = as.numeric(scale(T17ss[idx])),
                     pcscore = base$pcscore[idx], iss = base$iss_f[idx],
                     age = base$age[idx], gender = base$gender_f[idx],
                     site = base$site_f[idx])
    fit <- tryCatch(coxph(Surv(time, event) ~ score + pcscore + iss + age + gender + site,
                          data = df), error = function(e) NULL)
    if (!is.null(fit)) hrs <- c(hrs, exp(coef(fit)["score"]))
  }
  add_val("bootstrap", "adjusted_HR_95CI", "ssGSEA", ep,
          paste(round(median(hrs), 3),
                paste(round(quantile(hrs, c(.025, .975)), 3), collapse = "-"),
                sep = " / "), "median / 95% CI")
}
# PH assumption for adjusted model
for (ep in c("OS", "PFS")) {
  tm <- if (ep == "OS") base$os_time else base$pfs_time
  ev <- if (ep == "OS") base$os_event else base$pfs_event
  df <- data.frame(time = tm, event = ev, score = as.numeric(scale(T17ss)),
                   pcscore = base$pcscore, iss = base$iss_f, age = base$age,
                   gender = base$gender_f, site = base$site_f)
  fit <- coxph(Surv(time, event) ~ score + pcscore + iss + age + gender + site,
               data = df)
  zp <- cox.zph(fit)$table["score", "p"]
  add_val("PH", "cox_zph_p", "ssGSEA", ep, signif(zp, 3))
}
# tertile log-rank
tert <- cut(T17ss, breaks = quantile(T17ss, probs = 0:3 / 3),
            include.lowest = TRUE, labels = c("Low", "Mid", "High"))
for (ep in c("OS", "PFS")) {
  tm <- if (ep == "OS") base$os_time else base$pfs_time
  ev <- if (ep == "OS") base$os_event else base$pfs_event
  sd <- survdiff(Surv(tm, ev) ~ tert)
  add_val("KM", "tertile_logrank_p", "ssGSEA", ep,
          signif(1 - pchisq(sd$chisq, 2), 3))
  sel <- tert %in% c("Low", "High")
  sd2 <- survdiff(Surv(tm[sel], ev[sel]) ~ droplevels(tert[sel]))
  add_val("KM", "low_vs_high_logrank_p", "ssGSEA", ep,
          signif(1 - pchisq(sd2$chisq, 1), 3))
}
add_val("TTLL12", "Wilcoxon_p", "ssGSEA", "TTLL12_group",
        signif(wilcox.test(T17ss ~ base$TTLL12_group)$p.value, 4))
# leave-one-gene-out on curated marker z matrix
zb17 <- read.delim(file.path(cur, "wbm_type17_marker_expr_z.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
zb <- data.matrix(zb17[, -1, drop = FALSE])
g17 <- colnames(zb)
loo <- do.call(rbind, lapply(g17, function(gene) {
  sc <- rowMeans(zb[, setdiff(g17, gene), drop = FALSE])
  out1 <- cox_metrics(base$os_time, base$os_event, sc)
  out2 <- cox_metrics(base$pfs_time, base$pfs_event, sc)
  data.frame(omitted_gene = gene, OS_HR = out1["HR"], OS_p = out1["p"],
             PFS_HR = out2["HR"], PFS_p = out2["p"], stringsAsFactors = FALSE)
}))
write.table(loo, file.path(out, "wbm_type17_leaveoneout.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
add_val("leave_one_out", "OS_HR_range", "mean_z", "OS",
        paste(round(range(loo$OS_HR), 3), collapse = "-"))
add_val("leave_one_out", "OS_p_range", "mean_z", "OS",
        paste(signif(range(loo$OS_p), 3), collapse = "-"))
add_val("leave_one_out", "PFS_HR_range", "mean_z", "PFS",
        paste(round(range(loo$PFS_HR), 3), collapse = "-"))
add_val("leave_one_out", "PFS_p_range", "mean_z", "PFS",
        paste(signif(range(loo$PFS_p), 3), collapse = "-"))
t17val <- do.call(rbind, val_rows)
write.table(t17val, file.path(out, "wbm_type17_validation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Type17 correlations with other scores
corr_out <- rbind(
  do.call(rbind, lapply(setdiff(colnames(s28ss), "Type 17 T helper cell"), function(ft) {
    data.frame(family = "28_cell_ssGSEA", feature = ft,
               rho = cor(T17ss, s28ss[base$sample_id, ft], method = "spearman"))
  })),
  do.call(rbind, lapply(colnames(s29ss), function(ft) {
    data.frame(family = "29_signature_ssGSEA", feature = ft,
               rho = cor(T17ss, s29ss[base$sample_id, ft], method = "spearman"))
  }))
)
corr_out <- corr_out[order(-abs(corr_out$rho)), ]
write.table(corr_out, file.path(out, "wbm_type17_correlations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 5. longitudinal paired changes A -> B ----
a <- pd[pd$pointgroup == "A_BeforeTreatment", c("sample_id", "patient_id")]
b <- pd[pd$pointgroup == "B_PostTreatmentPreTransplant", c("sample_id", "patient_id")]
mm <- merge(a, b, by = "patient_id", suffixes = c("_A", "_B"))
method_all <- list(
  s28_ssGSEA = s28ss, s28_mean_z = s28z, s28_rankmean = s28rank,
  s29_ssGSEA = s29ss, s29_mean_z = s29z
)
long <- do.call(rbind, lapply(names(method_all), function(meth) {
  mat <- method_all[[meth]]
  do.call(rbind, lapply(colnames(mat), function(ft) {
    d <- mat[mm$sample_id_B, ft] - mat[mm$sample_id_A, ft]
    d <- d[!is.na(d)]
    p <- if (length(d) < 5) NA_real_ else if (all(d == 0)) 1 else
      suppressWarnings(wilcox.test(d, mu = 0, exact = FALSE)$p.value)
    data.frame(method = meth, feature = ft, n = length(d),
               median_diff_sd = median(d), p = p,
               stringsAsFactors = FALSE)
  }))
}))
long$fdr <- ave(long$p, long$method, FUN = add_fdr)
write.table(long, file.path(out, "wbm_longitudinal_A_to_B.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

pc_long <- do.call(rbind, lapply(c("pcscore", "pcflow", "pc_combest"), function(nm) {
  va <- pd[match(mm$sample_id_A, pd$sample_id), nm]
  vb <- pd[match(mm$sample_id_B, pd$sample_id), nm]
  ok <- !is.na(va) & !is.na(vb)
  d <- vb[ok] - va[ok]
  p <- if (sum(ok) < 10) NA_real_ else if (all(d == 0)) 1 else
    suppressWarnings(wilcox.test(d, mu = 0, exact = FALSE)$p.value)
  data.frame(measure = nm, n = sum(ok), median_baseline = median(va[ok]),
             median_post = median(vb[ok]), median_diff = median(d), p = p)
}))
write.table(pc_long, file.path(out, "wbm_longitudinal_pc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("WBM broad analysis tables written.")
