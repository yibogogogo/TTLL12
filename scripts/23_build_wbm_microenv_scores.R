#!/usr/bin/env Rscript
# Build multi-method immune/stromal scores for the GSE136324 whole bone marrow
# (WBM) bulk cohort (867 samples, 436 patients, 8 time points).
#
# Methods:
#   1. ssGSEA (self-implemented, alpha=0.25; validated against the old GSVA
#      ssGSEA matrix for 29 signatures; Pearson r = 1 for all 29)
#   2. marker mean z-score (genes scaled across all 867 samples)
#   3. marker rank-mean score (mean within-sample rank of marker genes)
#   4. CIBERSORT LM22 (existing old result matrix, 794 matched samples)
#
# Scores for methods 1-3 are scaled to baseline (A_BeforeTreatment, n=354)
# mean=0, SD=1 for all 867 samples; this makes hazard ratios "per baseline SD"
# and makes longitudinal differences comparable.
#
# Inputs: immune/.RData via TTLL12_IMMUNE_DIR (not committed; objects:
#   gset [GSE136324 ExpressionSet], exprSet [17,912 x 867 log2 matrix],
#   genesets [28 cell types x marker columns], geneset [29 signatures list],
#   ssGSEA_matrix [old GSVA, 29 x 794], result [old CIBERSORT LM22, 794 x 25],
#   immunegroup [old 794 matched samples with TTLL12_group])
#
# Outputs (curated, committed):
#   wbm_samples.tsv
#   wbm_baseline_samples.tsv
#   wbm_cohort_summary.tsv
#   wbm_scores28_ssgsea_z.tsv
#   wbm_scores28_meanz_z.tsv
#   wbm_scores28_rankmean_z.tsv
#   wbm_scores29_ssgsea_z.tsv
#   wbm_scores29_meanz_z.tsv
#   wbm_cibersort_scores.tsv
#   wbm_method_validation.tsv
#   wbm_cibersort_qc_summary.tsv
#   wbm_cibersort_vs_marker.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages(library(Biobase))

raw_dir <- Sys.getenv("TTLL12_IMMUNE_DIR", file.path(root, "data", "raw", "immune"))
curated_dir <- file.path(root, "data", "curated")
dir.create(curated_dir, recursive = TRUE, showWarnings = FALSE)

e <- new.env()
suppressWarnings(load(file.path(raw_dir, ".RData"), envir = e))
pd <- pData(e$gset)
expr <- as.matrix(e$exprSet)
stopifnot(identical(rownames(pd), colnames(expr)))

getcol <- function(df, nm) {
  cand <- c(paste0(nm, ":ch1"), nm)
  for (cc in cand) {
    if (cc %in% colnames(df)) return(as.character(df[[cc]]))
  }
  i <- grep(paste0("^", nm, "[:.]"), colnames(df))
  if (!length(i)) i <- grep(nm, colnames(df), fixed = TRUE)
  if (!length(i)) return(rep(NA_character_, nrow(df)))
  as.character(df[[i[1]]])
}
g <- function(nm) getcol(pd, nm)

samples <- pd$geo_accession
pd2 <- data.frame(
  sample_id = samples,
  patient_id = trimws(g("fnpatid")),
  pointgroup = g("pointgroup"),
  is_baseline = g("pointgroup") == "A_BeforeTreatment",
  site = g("processed_site"),
  batch = g("batch"),
  iss = g("iss"),
  gender = g("gender"),
  age = suppressWarnings(as.numeric(g("ageatsampledate"))),
  os_time = suppressWarnings(as.numeric(g("monthsos"))),
  os_censored = as.logical(g("censos.ar")),
  pfs_time = suppressWarnings(as.numeric(g("monthspfs"))),
  pfs_censored = as.logical(g("censpfs.ar")),
  pcflow = suppressWarnings(as.numeric(g("pre_sort_flow_plasmacellpercent"))),
  pc_bm = suppressWarnings(as.numeric(g("pc_bmbxnum"))),
  pc_combest = suppressWarnings(as.numeric(g("pc_combest"))),
  pcscore = suppressWarnings(as.numeric(g("pcscorebiopsy"))),
  tc_cluster = g("cluster"),
  gep_highrisk = g("gep_highrisk"),
  stringsAsFactors = FALSE
)
pd2$os_event <- as.integer(!pd2$os_censored)
pd2$pfs_event <- as.integer(!pd2$pfs_censored)
# TTLL12 High/Low group is only defined in the 794 old matched WBM samples,
# and its baseline subset is the 326 paired GSE136337 patients.
pd2$TTLL12_group <- e$immunegroup$TTLL12_group[
  match(pd2$sample_id, e$immunegroup$BM_geo_accession)]
pd2$TTLL12_group <- factor(pd2$TTLL12_group, levels = c("Low", "High"))

write.table(pd2, file.path(curated_dir, "wbm_samples.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
base <- pd2[pd2$is_baseline, ]
write.table(base, file.path(curated_dir, "wbm_baseline_samples.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

pt <- table(pd2$pointgroup)
audit <- data.frame(
  item = c("WBM samples", "WBM patients",
           paste0("pointgroup:", names(pt)),
           "baseline samples", "baseline patients",
           "baseline OS events", "baseline PFS events",
           "baseline with CIBERSORT", "baseline paired CD138+ (TTLL12 group)",
           "baseline paired Low", "baseline paired High",
           "GSE136337 CD138+ baseline samples"),
  value = c(nrow(pd2), length(unique(pd2$patient_id)),
            as.integer(pt), nrow(base), length(unique(base$patient_id)),
            sum(base$os_event), sum(base$pfs_event),
            sum(!is.na(base$pcscore) & base$sample_id %in% rownames(e$result)),
            sum(!is.na(base$TTLL12_group)),
            sum(base$TTLL12_group == "Low", na.rm = TRUE),
            sum(base$TTLL12_group == "High", na.rm = TRUE),
            length(unique(e$pdata_136337$geo_accession))),
  stringsAsFactors = FALSE
)
write.table(audit, file.path(curated_dir, "wbm_cohort_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- gene sets ----
gs <- e$genesets
sets28 <- lapply(seq_len(nrow(gs)), function(i) {
  v <- as.character(unlist(gs[i, -1]))
  unique(v[!is.na(v) & v != "" & v != "NA"])
})
names(sets28) <- as.character(gs[[1]])
sets29 <- lapply(e$geneset, function(v) {
  unique(as.character(v)[!is.na(v) & v != "" & v != "NA"])
})

# ---- self-implemented ssGSEA (alpha=0.25) ----
# Ranks: high expression -> high rank; weighted ECDF difference; sign chosen
# to match GSVA's ssGSEA convention (validated below, r = 1 with old GSVA).
score_ssgsea <- function(expr_mat, sets, alpha = 0.25) {
  N <- nrow(expr_mat)
  R <- apply(expr_mat, 2, rank, ties.method = "average")
  rownames(R) <- rownames(expr_mat)
  W <- R^alpha
  total_w <- colSums(W)
  total_wr <- colSums(W * (N - R + 1))
  out <- sapply(sets, function(set) {
    set <- intersect(set, rownames(R))
    if (length(set) < 1) return(rep(NA_real_, ncol(R)))
    Win <- W[set, , drop = FALSE]
    Rin <- R[set, , drop = FALSE]
    Sin <- colSums(Win)
    num_in <- colSums(Win * (N - Rin + 1))
    -(num_in / Sin - (total_wr - num_in) / (total_w - Sin))
  })
  rownames(out) <- colnames(expr_mat)
  out
}

score_meanz <- function(expr_mat, sets) {
  z <- t(scale(t(expr_mat)))
  out <- sapply(sets, function(set) {
    set <- intersect(set, rownames(z))
    if (length(set) < 1) return(rep(NA_real_, ncol(z)))
    colMeans(z[set, , drop = FALSE], na.rm = TRUE)
  })
  rownames(out) <- colnames(expr_mat)
  out
}

score_rankmean <- function(expr_mat, sets) {
  R <- apply(expr_mat, 2, rank, ties.method = "average")
  rownames(R) <- rownames(expr_mat)
  out <- sapply(sets, function(set) {
    set <- intersect(set, rownames(R))
    if (length(set) < 1) return(rep(NA_real_, ncol(R)))
    colMeans(R[set, , drop = FALSE], na.rm = TRUE)
  })
  rownames(out) <- colnames(expr_mat)
  out
}

s28_ss <- score_ssgsea(expr, sets28)
s29_ss <- score_ssgsea(expr, sets29)
s28_z <- score_meanz(expr, sets28)
s29_z <- score_meanz(expr, sets29)
s28_rank <- score_rankmean(expr, sets28)

# baseline-standardize each feature (baseline mean 0, SD 1)
base_ids <- base$sample_id
std_baseline <- function(mat) {
  mu <- colMeans(mat[base_ids, , drop = FALSE], na.rm = TRUE)
  s <- apply(mat[base_ids, , drop = FALSE], 2, sd, na.rm = TRUE)
  out <- sweep(mat, 2, mu, "-")
  out <- sweep(out, 2, s, "/")
  out[, !is.finite(colMeans(out, na.rm = TRUE)) | s == 0] <- NA
  out
}
s28_ss_z <- std_baseline(s28_ss)
s29_ss_z <- std_baseline(s29_ss)
s28_z_z <- std_baseline(s28_z)
s29_z_z <- std_baseline(s29_z)
s28_rank_z <- std_baseline(s28_rank)

write_scores <- function(mat, file) {
  d <- data.frame(sample_id = rownames(mat), mat, check.names = FALSE)
  write.table(d, file.path(curated_dir, file), sep = "\t", quote = FALSE,
              row.names = FALSE)
}
write_scores(s28_ss_z, "wbm_scores28_ssgsea_z.tsv")
write_scores(s28_z_z, "wbm_scores28_meanz_z.tsv")
write_scores(s28_rank_z, "wbm_scores28_rankmean_z.tsv")
write_scores(s29_ss_z, "wbm_scores29_ssgsea_z.tsv")
write_scores(s29_z_z, "wbm_scores29_meanz_z.tsv")

# Type17 marker genes' baseline gene-wise z-scores (for leave-one-gene-out
# sensitivity without re-reading the raw expression matrix).
g17 <- intersect(sets28[["Type 17 T helper cell"]], rownames(expr))
zb17 <- scale(t(expr[g17, base_ids, drop = FALSE]))
write.table(data.frame(sample_id = base_ids, zb17, check.names = FALSE),
            file.path(curated_dir, "wbm_type17_marker_expr_z.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- existing CIBERSORT LM22 result ----
cib <- as.data.frame(e$result)
cib$sample_id <- rownames(cib)
write.table(cib, file.path(curated_dir, "wbm_cibersort_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- method validation ----
samp_old <- intersect(colnames(e$ssGSEA_matrix), rownames(s29_ss))
val <- do.call(rbind, lapply(colnames(s29_ss), function(sig) {
  data.frame(comparison = "custom_ssGSEA_vs_old_GSVA", feature = sig,
             r = cor(s29_ss[samp_old, sig], as.numeric(e$ssGSEA_matrix[sig, samp_old]),
                     use = "complete.obs"),
             n = length(samp_old), stringsAsFactors = FALSE)
}))
val <- rbind(val,
  do.call(rbind, lapply(colnames(s29_ss), function(sig) data.frame(
    comparison = "ssGSEA_vs_meanz", feature = sig,
    r = cor(s29_ss[, sig], s29_z[, sig], use = "complete.obs"), n = nrow(expr)))),
  do.call(rbind, lapply(colnames(s28_ss), function(sig) data.frame(
    comparison = "ssGSEA_vs_meanz", feature = sig,
    r = cor(s28_ss[, sig], s28_z[, sig], use = "complete.obs"), n = nrow(expr)))),
  do.call(rbind, lapply(colnames(s28_ss), function(sig) data.frame(
    comparison = "ssGSEA_vs_rankmean", feature = sig,
    r = cor(s28_ss[, sig], s28_rank[, sig], use = "complete.obs"), n = nrow(expr)))),
  do.call(rbind, lapply(colnames(s28_ss), function(sig) data.frame(
    comparison = "meanz_vs_rankmean", feature = sig,
    r = cor(s28_z[, sig], s28_rank[, sig], use = "complete.obs"), n = nrow(expr))))
)
write.table(val, file.path(curated_dir, "wbm_method_validation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# CIBERSORT QC summary (all 794 and baseline 326)
cib_qc <- cib[c("P-value", "Correlation", "RMSE")]
qc_sum <- rbind(
  data.frame(set = "all_794", n = nrow(cib),
             median_correlation = median(cib$Correlation, na.rm = TRUE),
             median_rmse = median(cib$RMSE, na.rm = TRUE)),
  data.frame(set = "baseline_326", n = sum(cib$sample_id %in% base_ids),
             median_correlation = median(cib$Correlation[cib$sample_id %in% base_ids], na.rm = TRUE),
             median_rmse = median(cib$RMSE[cib$sample_id %in% base_ids], na.rm = TRUE))
)
write.table(qc_sum, file.path(curated_dir, "wbm_cibersort_qc_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# selected CIBERSORT-vs-marker concordance (baseline samples present in both)
base_pairs <- read.delim(file.path(curated_dir, "immune_baseline_pairs.tsv"),
                         check.names = FALSE, stringsAsFactors = FALSE)
cib_b <- cib[match(base_pairs$BM_geo_accession, cib$sample_id), ]
bs28_ss <- s28_ss[base_pairs$BM_geo_accession, , drop = FALSE]
pairs <- list(
  c("T cells CD8", "Activated CD8 T cell"),
  c("T cells regulatory (Tregs)", "Regulatory T cell"),
  c("T cells follicular helper", "T follicular helper cell"),
  c("T cells gamma delta", "Gamma delta T cell"),
  c("NK cells resting", "Natural killer cell"),
  c("NK cells activated", "CD56dim natural killer cell"),
  c("Monocytes", "Monocyte"),
  c("Macrophages M0", "Macrophage"),
  c("Macrophages M1", "Macrophage"),
  c("Macrophages M2", "Macrophage"),
  c("Dendritic cells resting", "Immature dendritic cell"),
  c("Dendritic cells activated", "Activated dendritic cell"),
  c("Mast cells resting", "Mast cell"),
  c("Mast cells activated", "Mast cell"),
  c("Eosinophils", "Eosinophil"),
  c("Neutrophils", "Neutrophil"),
  c("B cells naive", "Immature  B cell"),
  c("B cells memory", "Memory B cell")
)
cm <- do.call(rbind, lapply(pairs, function(pp) data.frame(
  cibersort_cell = pp[1], marker_cell = pp[2],
  r = cor(cib_b[[pp[1]]], bs28_ss[, pp[2]], use = "complete.obs"),
  n = sum(!is.na(cib_b[[pp[1]]]) & !is.na(bs28_ss[, pp[2]])),
  stringsAsFactors = FALSE)))
write.table(cm, file.path(curated_dir, "wbm_cibersort_vs_marker.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# sanity: all signatures measured
stopifnot(nrow(s28_ss_z) == 867L, ncol(s28_ss_z) == 28L,
          nrow(s29_ss_z) == 867L, ncol(s29_ss_z) == 29L,
          !anyNA(s29_ss_z), nrow(cib) == 794L)
message("WBM multi-method scores written. Baseline samples: ", nrow(base),
        "; ssGSEA vs old GSVA r range: ",
        paste(round(range(val$r[val$comparison == "custom_ssGSEA_vs_old_GSVA"]), 6), collapse = "-"))
