#!/usr/bin/env Rscript
# Direction 2: multiple deconvolution/signature methods, cross-method concordance,
# tumor-subtracted pseudo-microenvironment and PC-residual sensitivity.
#
# Methods compared: MCP-counter marker mean, xCell-signature raw ssGSEA proxy,
# EPIC-reference marker proxy, quanTIseq TIL10 signature proxy, CIBERSORT LM22
# (existing), and 28-cell marker ssGSEA.
#
# Outputs (results/tables/):
#   deep_deconv_concordance.tsv
#   deep_deconv_method_summary.tsv
#   deep_deconv_pc_corr.tsv
#   deep_deconv_ttll12.tsv
#   deep_subtraction_concordance.tsv
#   deep_subtraction_ttll12.tsv
#   deep_subtraction_pc.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

cur <- file.path(root, "data", "curated")
out <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

read_scores <- function(file) {
  d <- read.delim(file.path(cur, file), check.names = FALSE, stringsAsFactors = FALSE)
  m <- data.matrix(d[, -1, drop = FALSE]); rownames(m) <- d$sample_id; m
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
paired$TTLL12_group <- factor(paired$TTLL12_group, levels = c("Low", "High"))
stopifnot(nrow(paired) == 326L)

mc <- read_scores("wbm_mcpcounter_z.tsv")
xc <- read_scores("wbm_xcell_z.tsv")
ep <- read_scores("wbm_epic_z.tsv")
qt <- read_scores("wbm_quantiseq_z.tsv")
m28 <- read_scores("wbm_scores28_ssgsea_z.tsv")
m29 <- read_scores("wbm_scores29_ssgsea_z.tsv")
cib <- read.delim(file.path(cur, "wbm_cibersort_scores.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
cib_mat <- data.matrix(cib[, 1:22, drop = FALSE]); rownames(cib_mat) <- cib$sample_id

# ---- canonical cell-type mapping across methods ----
canon <- list(
  B_cell = list(
    CIBERSORT = c("B cells naive", "B cells memory"), MCPcounter = "B lineage",
    xCell = "B-cells", EPIC = "Bcells", quanTIseq = "B.cells",
    marker28_ssGSEA = c("Activated B cell", "Immature  B cell", "Memory B cell")),
  CD4_T = list(
    CIBERSORT = c("T cells CD4 naive", "T cells CD4 memory resting",
                  "T cells CD4 memory activated"),
    xCell = "CD4+ T-cells", EPIC = "CD4_Tcells", quanTIseq = "T.cells.CD4",
    marker28_ssGSEA = c("Activated CD4 T cell", "Central memory CD4 T cell",
                        "Effector memeory CD4 T cell")),
  CD8_T = list(
    CIBERSORT = "T cells CD8", MCPcounter = "CD8 T cells",
    xCell = "CD8+ T-cells", EPIC = "CD8_Tcells", quanTIseq = "T.cells.CD8",
    marker28_ssGSEA = c("Activated CD8 T cell", "Central memory CD8 T cell",
                        "Effector memeory CD8 T cell")),
  Treg = list(
    CIBERSORT = "T cells regulatory (Tregs)", xCell = "Tregs",
    quanTIseq = "Tregs", marker28_ssGSEA = "Regulatory T cell"),
  NK = list(
    CIBERSORT = c("NK cells resting", "NK cells activated"),
    MCPcounter = "NK cells", xCell = "NK cells", EPIC = "NKcells",
    quanTIseq = "NK.cells",
    marker28_ssGSEA = c("Natural killer cell", "CD56bright natural killer cell",
                        "CD56dim natural killer cell")),
  Monocyte = list(
    CIBERSORT = "Monocytes", MCPcounter = "Monocytic lineage",
    xCell = "Monocytes", quanTIseq = "Monocytes",
    marker28_ssGSEA = "Monocyte"),
  Macrophage = list(
    CIBERSORT = c("Macrophages M0", "Macrophages M1", "Macrophages M2"),
    xCell = "Macrophages", EPIC = "Macrophages",
    quanTIseq = c("Macrophages.M1", "Macrophages.M2"),
    marker28_ssGSEA = "Macrophage"),
  DC = list(
    CIBERSORT = c("Dendritic cells resting", "Dendritic cells activated"),
    MCPcounter = "Myeloid dendritic cells", xCell = "DC",
    quanTIseq = "Dendritic.cells",
    marker28_ssGSEA = c("Activated dendritic cell", "Plasmacytoid dendritic cell",
                        "Immature dendritic cell")),
  Neutrophil = list(
    CIBERSORT = "Neutrophils", MCPcounter = "Neutrophils",
    xCell = "Neutrophils", quanTIseq = "Neutrophils",
    marker28_ssGSEA = "Neutrophil"),
  Endothelial = list(
    MCPcounter = "Endothelial cells", xCell = "Endothelial cells",
    EPIC = "Endothelial"),
  Fibroblast = list(
    MCPcounter = "Fibroblasts", xCell = "Fibroblasts", EPIC = "CAFs"),
  Plasma_cell = list(
    CIBERSORT = "Plasma cells", xCell = "Plasma cells")
)
method_mats <- list(CIBERSORT = cib_mat, MCPcounter = mc, xCell = xc,
                    EPIC = ep, quanTIseq = qt, marker28_ssGSEA = m28)
summarize_cell <- function(method, cols) {
  mat <- method_mats[[method]]
  cols <- intersect(cols, colnames(mat))
  if (!length(cols)) return(rep(NA_real_, nrow(paired)))
  if (method %in% c("CIBERSORT", "quanTIseq")) {
    rowSums(mat[paired$sample_id, cols, drop = FALSE], na.rm = TRUE)
  } else {
    rowMeans(mat[paired$sample_id, cols, drop = FALSE], na.rm = TRUE)
  }
}
# build method x cell matrices for paired samples
canon_scores <- list()
for (cell in names(canon)) {
  for (meth in names(method_mats)) {
    if (!is.null(canon[[cell]][[meth]])) {
      canon_scores[[paste(cell, meth, sep = "||")]] <- summarize_cell(meth, canon[[cell]][[meth]])
    }
  }
}
# pairwise correlations per canonical cell type
conc <- list()
for (cell in names(canon)) {
  methods_here <- intersect(names(method_mats), names(canon[[cell]]))
  if (length(methods_here) < 2) next
  for (i in seq_along(methods_here)) for (j in seq_len(i - 1)) {
    if (j >= i) next
    m1 <- methods_here[i]; m2 <- methods_here[j]
    x <- canon_scores[[paste(cell, m1, sep = "||")]]
    y <- canon_scores[[paste(cell, m2, sep = "||")]]
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 20) next
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
    conc[[length(conc) + 1]] <- data.frame(
      cell_type = cell, method1 = m1, method2 = m2, n = sum(ok),
      rho = unname(ct$estimate), p = ct$p.value, stringsAsFactors = FALSE)
  }
}
conc <- do.call(rbind, conc)
write.table(conc, file.path(out, "deep_deconv_concordance.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
summ <- aggregate(rho ~ method1 + method2, data = conc, FUN = function(z) c(median = median(z), mean = mean(z)))
summ <- do.call(data.frame, summ)
write.table(summ, file.path(out, "deep_deconv_method_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- deconvolution scores vs plasma-cell content ----
all_mats <- method_mats
pc_rows <- list()
for (meth in names(all_mats)) {
  mat <- all_mats[[meth]][paired$sample_id, , drop = FALSE]
  for (ft in colnames(mat)) {
    x <- mat[, ft]; y <- paired$pcscore
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 20 || length(unique(x[ok])) < 2) next
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
    pc_rows[[length(pc_rows) + 1]] <- data.frame(
      method = meth, feature = ft, n = sum(ok), rho = unname(ct$estimate),
      p = ct$p.value, stringsAsFactors = FALSE)
  }
}
pc_df <- do.call(rbind, pc_rows)
pc_df$fdr <- ave(pc_df$p, pc_df$method, FUN = function(p) p.adjust(p, "BH"))
pc_df <- pc_df[order(pc_df$p), ]
write.table(pc_df, file.path(out, "deep_deconv_pc_corr.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- deconvolution scores vs TTLL12 continuous (paired baseline) ----
tt_rows <- list()
for (meth in names(all_mats)) {
  mat <- all_mats[[meth]][paired$sample_id, , drop = FALSE]
  for (ft in colnames(mat)) {
    x <- mat[, ft]; y <- paired$TTLL12_z
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 20 || length(unique(x[ok])) < 2) next
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
    tt_rows[[length(tt_rows) + 1]] <- data.frame(
      method = meth, feature = ft, n = sum(ok), rho = unname(ct$estimate),
      p = ct$p.value, stringsAsFactors = FALSE)
  }
}
tt_df <- do.call(rbind, tt_rows)
tt_df$fdr <- ave(tt_df$p, tt_df$method, FUN = function(p) p.adjust(p, "BH"))
tt_df <- tt_df[order(tt_df$p), ]
write.table(tt_df, file.path(out, "deep_deconv_ttll12.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- tumor subtraction comparisons (paired 326) ----
raw <- read_scores("wbm_program_scores_z.tsv")[paired$sample_id, , drop = FALSE]
pseudo <- read_scores("wbm_tumor_subtracted_program_z.tsv")
pseudo <- pseudo[paired$sample_id, colnames(raw), drop = FALSE]
resid <- read_scores("wbm_program_pc_residual_z.tsv")[paired$sample_id, colnames(raw), drop = FALSE]
stopifnot(identical(dim(raw), dim(pseudo)), identical(colnames(raw), colnames(pseudo)))

sub_conc <- data.frame(program = colnames(raw))
for (i in seq_len(ncol(raw))) {
  x <- raw[, i]; y <- pseudo[, i]; ok <- is.finite(x) & is.finite(y)
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  sub_conc$raw_pseudo_rho[i] <- unname(ct$estimate)
  sub_conc$raw_pseudo_p[i] <- ct$p.value
}
write.table(sub_conc, file.path(out, "deep_subtraction_concordance.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sub_tt <- data.frame(program = colnames(raw))
for (i in seq_len(ncol(raw))) {
  for (kind in c("raw", "pseudo", "resid")) {
    x <- switch(kind, raw = raw[, i], pseudo = pseudo[, i], resid = resid[, i])
    y <- paired$TTLL12_z
    ok <- is.finite(x) & is.finite(y)
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
    sub_tt[[paste0(kind, "_rho")]][i] <- unname(ct$estimate)
    sub_tt[[paste0(kind, "_p")]][i] <- ct$p.value
  }
}
for (kind in c("raw", "pseudo", "resid")) {
  sub_tt[[paste0(kind, "_fdr")]] <- p.adjust(sub_tt[[paste0(kind, "_p")]], "BH")
}
sub_tt <- sub_tt[order(sub_tt$raw_p), ]
write.table(sub_tt, file.path(out, "deep_subtraction_ttll12.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sub_pc <- data.frame(program = colnames(raw))
for (i in seq_len(ncol(raw))) {
  for (kind in c("raw", "pseudo", "resid")) {
    x <- switch(kind, raw = raw[, i], pseudo = pseudo[, i], resid = resid[, i])
    y <- paired$pcscore
    ok <- is.finite(x) & is.finite(y)
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
    sub_pc[[paste0(kind, "_rho")]][i] <- unname(ct$estimate)
    sub_pc[[paste0(kind, "_p")]][i] <- ct$p.value
  }
}
write.table(sub_pc, file.path(out, "deep_subtraction_pc.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# immune marker/MCPcounter scores on pseudo-CD138- profiles vs raw
pseudo28 <- read_scores("wbm_tumor_subtracted_immune28_z.tsv")[paired$sample_id, , drop = FALSE]
pseudo_mcp <- read_scores("wbm_tumor_subtracted_mcpcounter_z.tsv")[paired$sample_id, , drop = FALSE]
imm_extra <- list(marker28_ssGSEA = list(raw = m28[paired$sample_id, , drop = FALSE],
                                        pseudo = pseudo28),
                  MCPcounter = list(raw = mc[paired$sample_id, , drop = FALSE],
                                    pseudo = pseudo_mcp))
imm_rows <- list()
for (meth in names(imm_extra)) {
  raw_m <- imm_extra[[meth]]$raw
  ps_m <- imm_extra[[meth]]$pseudo
  for (ft in colnames(raw_m)) {
    xr <- raw_m[, ft]; xp <- ps_m[, ft]
    ok <- is.finite(xr) & is.finite(xp)
    if (sum(ok) < 20) next
    ct_rp <- suppressWarnings(cor.test(xr[ok], xp[ok], method = "spearman"))
    ct_rt <- suppressWarnings(cor.test(xr[ok], paired$TTLL12_z[ok], method = "spearman"))
    ct_pt <- suppressWarnings(cor.test(xp[ok], paired$TTLL12_z[ok], method = "spearman"))
    ct_rpc <- suppressWarnings(cor.test(xr[ok], paired$pcscore[ok], method = "spearman"))
    ct_ppc <- suppressWarnings(cor.test(xp[ok], paired$pcscore[ok], method = "spearman"))
    imm_rows[[length(imm_rows) + 1]] <- data.frame(
      method = meth, feature = ft, n = sum(ok),
      raw_pseudo_rho = unname(ct_rp$estimate), raw_pseudo_p = ct_rp$p.value,
      raw_ttll12_rho = unname(ct_rt$estimate), raw_ttll12_p = ct_rt$p.value,
      pseudo_ttll12_rho = unname(ct_pt$estimate), pseudo_ttll12_p = ct_pt$p.value,
      raw_pc_rho = unname(ct_rpc$estimate), raw_pc_p = ct_rpc$p.value,
      pseudo_pc_rho = unname(ct_ppc$estimate), pseudo_pc_p = ct_ppc$p.value,
      stringsAsFactors = FALSE)
  }
}
imm_df <- do.call(rbind, imm_rows)
imm_df$raw_ttll12_fdr <- p.adjust(imm_df$raw_ttll12_p, "BH")
imm_df$pseudo_ttll12_fdr <- p.adjust(imm_df$pseudo_ttll12_p, "BH")
write.table(imm_df, file.path(out, "deep_subtraction_immune_methods.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("Deconvolution/tumor-subtraction analysis written. Canonical pairs: ",
        nrow(conc), "; deconv-PC rows: ", nrow(pc_df),
        "; deconv-TTLL12 rows: ", nrow(tt_df))
