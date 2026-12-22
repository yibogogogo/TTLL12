#!/usr/bin/env Rscript
# Corrected immune-infiltration analysis for the paired GSE136337 (CD138+
# plasma cells) / GSE136324 (whole bone marrow, WBM) cohort.
#
# The original immune analysis merged GSE136337 TTLL12 groups with ALL 794
# WBM samples from GSE136324 (401 patients), including 468 post-treatment
# samples and repeated time points. This script restricts to baseline WBM
# (GSE136324 pointgroup == "A_BeforeTreatment") with a unique, same-date
# 1:1 pair in GSE136337: n = 326 patients (Low 204 / High 122).
#
# Inputs (local raw files, not committed; set TTLL12_IMMUNE_DIR):
#   immune/.RData  (objects: immunegroup, result [CIBERSORT LM22],
#                  ssGSEA_matrix [29 signatures], genesets [28 cell types],
#                  exprSet_filtered, gset [GSE136324], pdata_136337)
#
# Outputs (curated, committed):
#   immune_baseline_pairs.tsv
#   immune_baseline_cibersort_scores.tsv
#   immune_baseline_cibersort_stats.tsv
#   immune_baseline_ssgsea29_scores.tsv
#   immune_baseline_ssgsea29_stats.tsv
#   immune_baseline_marker28_scores.tsv
#   immune_baseline_marker28_stats.tsv
#   immune_cohort_audit.tsv
#   immune_old_all794_cibersort_stats.tsv
#   immune_old_all794_ssgsea29_stats.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
})

raw_dir <- Sys.getenv("TTLL12_IMMUNE_DIR", file.path(root, "data", "raw", "immune"))
curated_dir <- file.path(root, "data", "curated")
dir.create(curated_dir, recursive = TRUE, showWarnings = FALSE)

e <- new.env()
suppressWarnings(load(file.path(raw_dir, ".RData"), envir = e))

getcol <- function(pd, nm) {
  cand <- c(paste0(nm, ":ch1"), nm)
  for (cc in cand) {
    if (cc %in% colnames(pd)) return(as.character(pd[[cc]]))
  }
  i <- grep(paste0("^", nm, "[:.]"), colnames(pd))
  if (!length(i)) i <- grep(nm, colnames(pd), fixed = TRUE)
  if (!length(i)) return(rep(NA_character_, nrow(pd)))
  as.character(pd[[i[1]]])
}

ig <- e$immunegroup
pd <- pData(e$gset)
ig$pointgroup <- getcol(pd, "pointgroup")[match(ig$BM_geo_accession, pd$geo_accession)]
ig$batch <- getcol(pd, "batch")[match(ig$BM_geo_accession, pd$geo_accession)]
ig$site <- getcol(pd, "processed_site")[match(ig$BM_geo_accession, pd$geo_accession)]
ig$iss <- getcol(pd, "iss")[match(ig$BM_geo_accession, pd$geo_accession)]
ig$age <- suppressWarnings(as.numeric(getcol(pd, "ageatsampledate")[match(ig$BM_geo_accession, pd$geo_accession)]))
ig$sex <- getcol(pd, "gender")[match(ig$BM_geo_accession, pd$geo_accession)]
ig$narrow_include <- getcol(pd, "narrow_include")[match(ig$BM_geo_accession, pd$geo_accession)]
ig$wide_outlier <- getcol(pd, "wide_pointoutlier")[match(ig$BM_geo_accession, pd$geo_accession)]
ig$date_wbm <- getcol(pd, "datesamplernbx")[match(ig$BM_geo_accession, pd$geo_accession)]
# GSE136337 CD138+ sample metadata
p337 <- e$pdata_136337
ig$date_pc <- getcol(p337, "datesamplernbx")[match(ig$geo_accession, p337$geo_accession)]

base <- ig[ig$pointgroup == "A_BeforeTreatment", ]
stopifnot(nrow(base) == 326L,
          !anyDuplicated(base$pid),
          !anyDuplicated(base$BM_geo_accession),
          all(base$narrow_include == "1"),
          all(base$wide_outlier == "0"))

# Verify the baseline WBM and CD138+ samples were drawn on the same date.
parse_date <- function(x) as.Date(x, tryFormats = c("%d-%b-%y", "%Y-%m-%d", "%d-%b-%Y"))
d_wbm <- parse_date(base$date_wbm)
d_pc <- parse_date(base$date_pc)
same_date_n <- sum(d_wbm == d_pc, na.rm = TRUE)
stopifnot(nrow(base) == 326L, same_date_n == 326L)

base$TTLL12_group <- factor(base$TTLL12_group, levels = c("Low", "High"))
base$patient_id <- trimws(sub("fnpatid:", "", base$pid))

pairs_out <- data.frame(
  patient_id = base$patient_id,
  BM_geo_accession = base$BM_geo_accession,
  PC_geo_accession = base$geo_accession,
  TTLL12_group = base$TTLL12_group,
  OS.time = base$OS.time,
  OS = base$OS,
  iss = base$iss,
  sex = base$sex,
  age = base$age,
  site = base$site,
  batch = base$batch,
  date_wbm = base$date_wbm,
  date_pc = base$date_pc,
  stringsAsFactors = FALSE
)
write.table(pairs_out, file.path(curated_dir, "immune_baseline_pairs.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- CIBERSORT (existing LM22 result matrix, subset to baseline pairs) ----
cib <- as.data.frame(e$result)
stopifnot(all(base$BM_geo_accession %in% rownames(cib)))
cib_b <- cib[match(base$BM_geo_accession, rownames(cib)), ]
stopifnot(identical(rownames(cib_b), base$BM_geo_accession))
cib_scores <- cbind(
  patient_id = base$patient_id,
  BM_geo_accession = base$BM_geo_accession,
  TTLL12_group = base$TTLL12_group,
  cib_b[, 1:22, drop = FALSE]
)
write.table(cib_scores, file.path(curated_dir, "immune_baseline_cibersort_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cib_stats_one <- function(d, group) {
  cells <- colnames(d)
  out <- data.frame(cell = cells, stringsAsFactors = FALSE)
  out$median_low <- vapply(cells, function(cc) median(d[[cc]][group == "Low"]), numeric(1))
  out$median_high <- vapply(cells, function(cc) median(d[[cc]][group == "High"]), numeric(1))
  out$mean_low <- vapply(cells, function(cc) mean(d[[cc]][group == "Low"]), numeric(1))
  out$mean_high <- vapply(cells, function(cc) mean(d[[cc]][group == "High"]), numeric(1))
  out$diff_high_minus_low <- out$mean_high - out$mean_low
  out$wilcox_p <- vapply(cells, function(cc) wilcox.test(d[[cc]] ~ group)$p.value, numeric(1))
  out$fdr_bh <- p.adjust(out$wilcox_p, "BH")
  out[order(out$wilcox_p), ]
}
cib_stats <- cib_stats_one(cib_b[, 1:22, drop = FALSE], base$TTLL12_group)
write.table(cib_stats, file.path(curated_dir, "immune_baseline_cibersort_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
old_cib <- cib_stats_one(cib[, 1:22, drop = FALSE], e$immunegroup$TTLL12_group)
write.table(old_cib, file.path(curated_dir, "immune_old_all794_cibersort_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# CIBERSORT QC (correlation / RMSE / permutation P in the old result matrix)
qc <- cib_b[, c("P-value", "Correlation", "RMSE")]
names(qc) <- c("pvalue", "correlation", "rmse")
qc$patient_id <- base$patient_id
qc$BM_geo_accession <- base$BM_geo_accession
qc$TTLL12_group <- base$TTLL12_group
write.table(qc, file.path(curated_dir, "immune_baseline_cibersort_qc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 29-gene-set ssGSEA scores (existing ssGSEA_matrix, subset baseline) ----
ss <- e$ssGSEA_matrix
stopifnot(all(base$BM_geo_accession %in% colnames(ss)))
ss_b <- ss[, base$BM_geo_accession, drop = FALSE]
stopifnot(identical(colnames(ss_b), base$BM_geo_accession))
ss_scores <- cbind(
  patient_id = base$patient_id,
  BM_geo_accession = base$BM_geo_accession,
  TTLL12_group = base$TTLL12_group,
  as.data.frame(t(ss_b))
)
write.table(ss_scores, file.path(curated_dir, "immune_baseline_ssgsea29_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

ss_stats_one <- function(mat, group) {
  design <- model.matrix(~ group)
  fit <- eBayes(lmFit(mat, design))
  tt <- topTable(fit, coef = "groupHigh", adjust = "BH", number = Inf)
  tt$mean_low <- rowMeans(mat[, group == "Low", drop = FALSE])
  tt$mean_high <- rowMeans(mat[, group == "High", drop = FALSE])
  tt$signature <- rownames(tt)
  tt <- tt[, c("signature", setdiff(colnames(tt), "signature"))]
  tt[order(tt$P.Value), ]
}
ss_stats <- ss_stats_one(ss_b, base$TTLL12_group)
write.table(ss_stats, file.path(curated_dir, "immune_baseline_ssgsea29_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
old_ss_stats <- ss_stats_one(ss, e$immunegroup$TTLL12_group)
write.table(old_ss_stats, file.path(curated_dir, "immune_old_all794_ssgsea29_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 28-cell-type marker scores (exploratory sensitivity) ----
# The saved mmc3-derived signature table has 28 rows: cell type + marker genes.
gs <- e$genesets
marker_sets <- lapply(seq_len(nrow(gs)), function(i) {
  v <- as.character(unlist(gs[i, -1]))
  unique(v[!is.na(v) & v != "" & v != "NA"])
})
names(marker_sets) <- as.character(gs[[1]])
expr_b <- e$exprSet_filtered[, base$BM_geo_accession, drop = FALSE]
z <- t(scale(t(as.matrix(expr_b))))
marker_scores <- sapply(marker_sets, function(g) {
  g <- intersect(g, rownames(z))
  if (length(g) < 2) return(rep(NA_real_, ncol(z)))
  colMeans(z[g, , drop = FALSE], na.rm = TRUE)
})
marker_out <- cbind(
  patient_id = base$patient_id,
  BM_geo_accession = base$BM_geo_accession,
  TTLL12_group = base$TTLL12_group,
  as.data.frame(marker_scores)
)
write.table(marker_out, file.path(curated_dir, "immune_baseline_marker28_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

marker_stats <- data.frame(cell = colnames(marker_scores), stringsAsFactors = FALSE)
marker_stats$mean_low <- colMeans(marker_scores[base$TTLL12_group == "Low", , drop = FALSE], na.rm = TRUE)
marker_stats$mean_high <- colMeans(marker_scores[base$TTLL12_group == "High", , drop = FALSE], na.rm = TRUE)
marker_stats$diff_high_minus_low <- marker_stats$mean_high - marker_stats$mean_low
marker_stats$wilcox_p <- apply(marker_scores, 2, function(v) wilcox.test(v ~ base$TTLL12_group)$p.value)
marker_stats$fdr_bh <- p.adjust(marker_stats$wilcox_p, "BH")
marker_stats <- marker_stats[order(marker_stats$wilcox_p), ]
write.table(marker_stats, file.path(curated_dir, "immune_baseline_marker28_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- cohort audit ----
pt <- table(ig$pointgroup)
samp_per_patient <- table(table(ig$pid))
audit <- data.frame(
  item = c(
    "GSE136337 CD138+ samples (all baseline)",
    "GSE136337 unique patients (all baseline)",
    "GSE136324 WBM samples (all timepoints)",
    "GSE136324 WBM unique patients",
    "Old merged WBM samples (401 patients)",
    "Old merged WBM baseline (A_BeforeTreatment)",
    "Old merged WBM post-baseline (all other pointgroups)",
    "Baseline paired 1:1 patients (same date)",
    "Baseline Low",
    "Baseline High",
    "Patients with 1/2/3/4/5 old WBM samples"
  ),
  value = c(
    426, length(unique(getcol(e$pdata_136337, "fnpatid"))),
    nrow(pd), length(unique(getcol(pd, "fnpatid"))),
    nrow(ig), pt["A_BeforeTreatment"], nrow(ig) - pt["A_BeforeTreatment"],
    nrow(base), sum(base$TTLL12_group == "Low"), sum(base$TTLL12_group == "High"),
    paste(as.integer(samp_per_patient), collapse = "/")
  ),
  stringsAsFactors = FALSE
)
write.table(audit, file.path(curated_dir, "immune_cohort_audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("Immune baseline cohort written: pairs =", nrow(base),
    "; group =", paste(names(table(base$TTLL12_group)), table(base$TTLL12_group), collapse = " "),
    "; same_date =", same_date_n, "/", nrow(base), "\n")
cat("CIBERSORT min FDR (baseline):", signif(min(cib_stats$fdr_bh), 3),
    "; ssGSEA29 min FDR (baseline):", signif(min(ss_stats$adj.P.Val), 3),
    "; marker28 min FDR (baseline):", signif(min(marker_stats$fdr_bh), 3), "\n")
cat("Old all-794 CIBERSORT min FDR:", signif(min(old_cib$fdr_bh), 3),
    "; old all-794 ssGSEA29 min FDR:", signif(min(old_ss_stats$adj.P.Val), 3), "\n")
