#!/usr/bin/env Rscript
# Falsification checks requested after the Astra-plan analysis:
#   1. PC-score spline adjustment and PC-tertile stratification for the robust
#      CD138+ biosynthetic <-> WBM hematopoiesis pairs.
#   2. Remove genes shared by the two gene sets and re-score those pairs.
#   3. Replace TTLL12 single-gene with the MMRF WGCNA blue-module score.
#   4. CD8 T cell x TTLL12 interaction robustness: PH assumption, bootstrap,
#      categorical TTLL12 group, CD8 tertile split.
#   5. Granulopoiesis/eosinophil/neutrophil survival with PC spline + b2m and
#      C-index increment.
#
# Outputs (results/tables/):
#   deep_falsify_pc_spline.tsv
#   deep_falsify_pc_tertile.tsv
#   deep_falsify_shared_genes.tsv
#   deep_falsify_ttll12_module.tsv
#   deep_falsify_cd8_interaction.tsv
#   deep_falsify_granulocyte.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages({
  library(Biobase)
  library(survival)
  library(splines)
})

cur <- file.path(root, "data", "curated")
out <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw_immune <- Sys.getenv("TTLL12_IMMUNE_DIR", file.path(root, "data", "raw", "immune"))
raw_surv <- Sys.getenv("TTLL12_SURVIVAL_DIR", file.path(root, "data", "raw", "survival"))

read_scores <- function(file) {
  d <- read.delim(file.path(cur, file), check.names = FALSE, stringsAsFactors = FALSE)
  m <- data.matrix(d[, -1, drop = FALSE]); rownames(m) <- d$sample_id; m
}
read_gmt <- function(file) {
  z <- readLines(file, warn = FALSE); parts <- strsplit(z, "\t")
  sets <- lapply(parts, function(x) unique(x[-c(1, 2)]))
  names(sets) <- vapply(parts, `[`, character(1), 1); sets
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
paired$iss_f <- factor(paired$iss, levels = c("I", "II", "III"))
paired$gender_f <- factor(paired$gender)
paired$site_f <- factor(paired$site)
stopifnot(nrow(paired) == 326L)

m_prog <- read_scores("wbm_program_scores_z.tsv")
m_mcp <- read_scores("wbm_mcpcounter_z.tsv")
m_xcell <- read_scores("wbm_xcell_z.tsv")
wbm_paired <- m_prog[paired$sample_id, , drop = FALSE]

# ---------- reconstruct gene sets ----------
gmt <- c(read_gmt("/media/yibo/sdb2/TTLL12/GSVA/c2.all.v2025.1.Hs.symbols.gmt"),
         read_gmt("/media/yibo/sdb2/TTLL12/GSVA/c5.all.v2025.1.Hs.symbols.gmt"))
cd_features <- c("TTLL12_z", setdiff(colnames(cd), c("sample_id", "patient_id",
                                                     "TTLL12_expr", "TTLL12_z",
                                                     "TTLL12_group")))
cd_sets <- list()
for (ft in cd_features) {
  if (ft == "TTLL12_z") next
  term <- sub("^GSVA_", "", ft); term <- sub("^CD_", "", term)
  if (term %in% names(gmt)) cd_sets[[ft]] <- gmt[[term]]
}
wbm_terms <- c(
  "REACTOME_INTERFERON_GAMMA_SIGNALING", "GOBP_RESPONSE_TO_TYPE_I_INTERFERON",
  "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION", "GOBP_T_CELL_MEDIATED_CYTOTOXICITY",
  "GOBP_MYELOID_LEUKOCYTE_MEDIATED_IMMUNITY", "GOBP_INFLAMMATORY_RESPONSE",
  "GOBP_GRANULOCYTE_DIFFERENTIATION", "GOBP_GRANULOCYTE_MIGRATION",
  "GOBP_ERYTHROCYTE_DEVELOPMENT", "GOBP_MEGAKARYOCYTE_DIFFERENTIATION",
  "GOBP_HEMATOPOIETIC_STEM_CELL_DIFFERENTIATION", "KEGG_HEMATOPOIETIC_CELL_LINEAGE",
  "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "GOBP_CELL_MATRIX_ADHESION",
  "GOBP_OSTEOCLAST_DIFFERENTIATION", "GOBP_OSTEOBLAST_DIFFERENTIATION",
  "GOBP_SPROUTING_ANGIOGENESIS", "REACTOME_CELLULAR_RESPONSE_TO_HYPOXIA",
  "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION", "KEGG_JAK_STAT_SIGNALING_PATHWAY",
  "KEGG_CHEMOKINE_SIGNALING_PATHWAY", "REACTOME_SIGNALING_BY_INTERLEUKINS",
  "REACTOME_IL_6_TYPE_CYTOKINE_RECEPTOR_LIGAND_INTERACTIONS",
  "GOBP_PURINE_NUCLEOTIDE_BIOSYNTHETIC_PROCESS", "GOBP_GLUTAMINE_METABOLIC_PROCESS",
  "GOBP_AMINO_ACID_METABOLIC_PROCESS", "KEGG_GLYCOLYSIS_GLUCONEOGENESIS",
  "KEGG_OXIDATIVE_PHOSPHORYLATION", "GOBP_HEMOGLOBIN_METABOLIC_PROCESS",
  "REACTOME_HEME_BIOSYNTHESIS", "GOBP_CELL_CYCLE", "GOBP_DNA_REPLICATION"
)
wbm_sets <- gmt[wbm_terms]
names(wbm_sets) <- sub("^GOBP_|^GOCC_|^GOMF_|^KEGG_|^REACTOME_", "", names(wbm_sets))
custom_panels <- list(
  NICHE_MSC = c("CXCL12", "LEPR", "KITLG", "PDGFRA", "PDGFRB", "DCN",
                "COL1A1", "COL1A2", "COL3A1", "SPARC", "FN1", "COL5A1"),
  NICHE_INFLAMMATORY = c("IL6", "CCL2", "CXCL8", "PTGS2", "ICAM1", "VCAM1"),
  NICHE_SURVIVAL = c("TNFSF13", "TNFSF13B", "IL6", "CXCL12", "IGF1", "HGF",
                     "VCAM1", "ICAM1", "FN1"),
  NICHE_ADHESION_ECM = c("VCAM1", "ICAM1", "FN1", "COL1A1", "COL1A2",
                         "COL3A1", "MMP2", "MMP9", "SPARC", "ITGA4", "ITGB1"),
  NICHE_OSTEOBLAST = c("RUNX2", "ALPL", "BGLAP", "SP7", "COL1A1"),
  NICHE_OSTEOCLAST = c("ACP5", "CTSK", "NFATC1", "MMP9", "ATP6V0D2", "DCSTAMP"),
  NICHE_ENDOTHELIAL = c("PECAM1", "VWF", "KDR", "CDH5", "CLDN5", "ENG"),
  NICHE_HYPOXIA = c("CA9", "SLC2A1", "VEGFA", "LDHA", "PGK1", "HK2", "ADM"),
  HEMATOPOIETIC_PAN = c("CD34", "KIT", "PROM1", "SPINK2", "MEIS1", "HLF", "AVP"),
  GRANULOPOIESIS = c("CSF3R", "ELANE", "MPO", "PRTN3", "AZU1", "CTSG", "LTF",
                     "CAMP", "S100A8", "S100A9"),
  ERYTHROPOIESIS = c("GYPA", "ALAS2", "KLF1", "GATA1", "HBB", "HBA1", "HBA2",
                     "EPOR", "CA1"),
  MEGAKARYOCYTE = c("PF4", "PPBP", "ITGA2B", "VWF", "GATA1", "RUNX1"),
  IRON_HEME = c("HMOX1", "FTH1", "FTL", "TFRC", "SLC40A1", "HAMP")
)
wbm_sets <- c(wbm_sets, custom_panels)
# matrix of scores for paired
cd_mat <- data.matrix(cd[match(paired$PC_geo_accession, cd$sample_id),
                         cd_features, drop = FALSE])
rownames(cd_mat) <- paired$sample_id

# robust cross-compartment pairs from prior round
cc <- read.delim(file.path(out, "deep_cross_compartment_corr.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
pp <- read.delim(file.path(out, "deep_cross_compartment_partial.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
ee <- read.delim(file.path(out, "deep_cross_compartment_perm.tsv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
mg <- merge(cc, pp[, c("cd138_feature", "wbm_program", "partial_rho", "partial_p", "partial_fdr")],
            by = c("cd138_feature", "wbm_program"))
mg <- merge(mg, ee[, c("cd138_feature", "wbm_program", "empirical_p", "empirical_fdr")],
            by = c("cd138_feature", "wbm_program"))
robust <- mg[mg$fdr < 0.05 & mg$partial_fdr < 0.05 & mg$empirical_fdr < 0.05, ]
cat("robust pairs:", nrow(robust), "\n")

# ---------- 1. PC spline and PC tertiles ----------
resid_rank <- function(v, covars) {
  fit <- lm(rank(v) ~ pcscore + iss_f + age + gender_f + site_f, data = covars)
  residuals(fit)
}
pc_spline_rows <- list()
pc_tert_rows <- list()
cov_df <- data.frame(pcscore = paired$pcscore, iss_f = paired$iss_f,
                     age = paired$age, gender_f = paired$gender_f,
                     site_f = paired$site_f)
pc_tert <- cut(paired$pcscore, breaks = quantile(paired$pcscore, probs = 0:3 / 3),
               include.lowest = TRUE, labels = c("T1", "T2", "T3"))
for (i in seq_len(nrow(robust))) {
  cdf <- robust$cd138_feature[i]; wft <- robust$wbm_program[i]
  if (!cdf %in% colnames(cd_mat) || !wft %in% colnames(wbm_paired)) next
  x <- cd_mat[, cdf]; y <- wbm_paired[, wft]
  ok <- is.finite(x) & is.finite(y) & complete.cases(cov_df)
  # spline partial correlation on residuals
  rx <- resid(lm(rank(x[ok]) ~ ns(pcscore, 3) + iss_f + age + gender_f + site_f,
                 data = cov_df[ok, ]))
  ry <- resid(lm(rank(y[ok]) ~ ns(pcscore, 3) + iss_f + age + gender_f + site_f,
                 data = cov_df[ok, ]))
  ct <- suppressWarnings(cor.test(rx, ry, method = "pearson"))
  pc_spline_rows[[length(pc_spline_rows) + 1]] <- data.frame(
    cd138_feature = cdf, wbm_program = wft, n = sum(ok),
    raw_rho = robust$rho[i], linear_partial_rho = robust$partial_rho[i],
    spline_partial_rho = unname(ct$estimate), spline_p = ct$p.value,
    stringsAsFactors = FALSE)
  for (tt in levels(pc_tert)) {
    sel <- pc_tert == tt
    x2 <- x[sel]; y2 <- y[sel]; ok2 <- is.finite(x2) & is.finite(y2)
    ctt <- suppressWarnings(cor.test(x2[ok2], y2[ok2], method = "spearman"))
    pc_tert_rows[[length(pc_tert_rows) + 1]] <- data.frame(
      cd138_feature = cdf, wbm_program = wft, pc_tertile = tt,
      n = sum(ok2), rho = unname(ctt$estimate), p = ctt$p.value,
      stringsAsFactors = FALSE)
  }
}
pc_spline <- do.call(rbind, pc_spline_rows)
pc_spline$spline_fdr <- p.adjust(pc_spline$spline_p, "BH")
write.table(pc_spline, file.path(out, "deep_falsify_pc_spline.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
pc_tert <- do.call(rbind, pc_tert_rows)
write.table(pc_tert, file.path(out, "deep_falsify_pc_tertile.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- 2. remove shared genes and re-score robust pairs ----------
e <- new.env(); suppressWarnings(load(file.path(raw_immune, ".RData"), envir = e))
expr_w <- as.matrix(e$exprSet)
e2 <- new.env(); load(file.path(raw_surv, "data_OS_136337.Rdata"), envir = e2)
d337 <- e2$data_OS_136337
expr_c <- t(as.matrix(d337[, -(1:3)])); colnames(expr_c) <- d337$ID
Wp <- expr_w[, paired$sample_id, drop = FALSE]
Cp <- expr_c[, paired$PC_geo_accession, drop = FALSE]
# precompute weighted ranks once
rank_w <- apply(Wp, 2, rank, ties.method = "average"); Ww <- rank_w^0.25
tw_w <- colSums(Ww); twr_w <- colSums(Ww * (nrow(Ww) - rank_w + 1))
rank_c <- apply(Cp, 2, rank, ties.method = "average"); Wc <- rank_c^0.25
tw_c <- colSums(Wc); twr_c <- colSums(Wc * (nrow(Wc) - rank_c + 1))
score_from_cache <- function(rank_mat, weight_mat, tw, twr, set) {
  set <- intersect(set, rownames(rank_mat))
  if (length(set) < 1) return(rep(NA_real_, ncol(rank_mat)))
  Win <- weight_mat[set, , drop = FALSE]; Rin <- rank_mat[set, , drop = FALSE]
  Sin <- colSums(Win); num_in <- colSums(Win * (nrow(rank_mat) - Rin + 1))
  -(num_in / Sin - (twr - num_in) / (tw - Sin))
}
shared_rows <- list()
for (i in seq_len(nrow(robust))) {
  cdf <- robust$cd138_feature[i]; wft <- robust$wbm_program[i]
  if (!cdf %in% names(cd_sets) || !wft %in% names(wbm_sets)) next
  sc <- intersect(cd_sets[[cdf]], rownames(Cp))
  sw <- intersect(wbm_sets[[wft]], rownames(Wp))
  shared <- intersect(sc, sw)
  sc2 <- setdiff(sc, shared); sw2 <- setdiff(sw, shared)
  x <- score_from_cache(rank_c, Wc, tw_c, twr_c, sc2)
  y <- score_from_cache(rank_w, Ww, tw_w, twr_w, sw2)
  ok <- is.finite(x) & is.finite(y)
  rho0 <- NA_real_; p0 <- NA_real_
  if (sum(ok) > 10) { ctt <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")); rho0 <- unname(ctt$estimate); p0 <- ctt$p.value }
  shared_rows[[length(shared_rows) + 1]] <- data.frame(
    cd138_feature = cdf, wbm_program = wft,
    n_cd_genes = length(sc), n_wbm_genes = length(sw), n_shared = length(shared),
    n_cd_after = length(sc2), n_wbm_after = length(sw2),
    original_rho = robust$rho[i], rho_no_shared = rho0, p_no_shared = p0,
    stringsAsFactors = FALSE)
}
shared_df <- do.call(rbind, shared_rows)
shared_df$fdr_no_shared <- p.adjust(shared_df$p_no_shared, "BH")
write.table(shared_df, file.path(out, "deep_falsify_shared_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- 3. TTLL12 WGCNA blue-module score ----------
wgc <- read.delim(file.path(cur, "wgcna_mmrf_module_colors.tsv"),
                  check.names = FALSE, stringsAsFactors = FALSE)
blue <- intersect(wgc$gene[wgc$module_color == "blue"], rownames(Cp))
# mean gene-wise z score over 326 paired CD138+ samples
zblue <- t(scale(t(Cp[blue, , drop = FALSE])))
blue_score <- colMeans(zblue, na.rm = TRUE)
blue_score <- as.numeric(scale(blue_score))
names(blue_score) <- colnames(Cp)
blue_paired <- blue_score[paired$PC_geo_accession]
mod_rows <- list()
for (j in seq_len(ncol(wbm_paired))) {
  wft <- colnames(wbm_paired)[j]
  y <- wbm_paired[paired$sample_id, wft]
  x <- blue_paired
  ok <- is.finite(x) & is.finite(y)
  ctr <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  # PC spline partial
  rx <- resid(lm(rank(x[ok]) ~ ns(pcscore, 3) + iss_f + age + gender_f + site_f,
                 data = cov_df[ok, ]))
  ry <- resid(lm(rank(y[ok]) ~ ns(pcscore, 3) + iss_f + age + gender_f + site_f,
                 data = cov_df[ok, ]))
  ctp <- suppressWarnings(cor.test(rx, ry, method = "pearson"))
  # TTLL12 single gene for comparison
  ctt <- suppressWarnings(cor.test(paired$TTLL12_z[ok], y[ok], method = "spearman"))
  mod_rows[[length(mod_rows) + 1]] <- data.frame(
    wbm_program = wft, n = sum(ok), module_rho = unname(ctr$estimate),
    module_p = ctr$p.value, module_spline_partial_rho = unname(ctp$estimate),
    module_spline_p = ctp$p.value, ttll12_single_rho = unname(ctt$estimate),
    ttll12_single_p = ctt$p.value, stringsAsFactors = FALSE)
}
mod_df <- do.call(rbind, mod_rows)
mod_df$module_fdr <- p.adjust(mod_df$module_p, "BH")
mod_df$module_spline_fdr <- p.adjust(mod_df$module_spline_p, "BH")
mod_df <- mod_df[order(mod_df$module_p), ]
write.table(mod_df, file.path(out, "deep_falsify_ttll12_module.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- 4. CD8 x TTLL12 interaction robustness ----------
cd8 <- m_mcp[paired$sample_id, "CD8 T cells"]
cov_int <- c("pcscore", "iss_f", "age", "gender_f", "site_f")
fit_int <- function(time, event, tt, sc, group = NULL) {
  df <- data.frame(time = time, event = event, tt = as.numeric(scale(tt)),
                   score = as.numeric(scale(sc)),
                   pcscore = paired$pcscore, iss_f = paired$iss_f,
                   age = paired$age, gender_f = paired$gender_f,
                   site_f = paired$site_f)
  if (is.null(group)) f <- Surv(time, event) ~ tt * score + pcscore + iss_f + age + gender_f + site_f
  else {
    df$grp <- factor(group, levels = c("Low", "High"))
    f <- Surv(time, event) ~ grp * score + pcscore + iss_f + age + gender_f + site_f
  }
  fit <- coxph(f, data = df)
  s <- summary(fit)
  int_name <- grep(":", rownames(s$coefficients), value = TRUE)[1]
  list(fit = fit, s = s, int_name = int_name,
       HR = s$conf.int[int_name, 1], lower = s$conf.int[int_name, 3],
       upper = s$conf.int[int_name, 4],
       p = s$coefficients[int_name, 5], n = s$n,
       ph_p = tryCatch(cox.zph(fit)$table[int_name, "p"], error = function(e) NA_real_))
}
cd8_rows <- list()
for (ep in c("PFS", "OS")) {
  tm <- if (ep == "PFS") paired$pfs_time else paired$os_time
  ev <- if (ep == "PFS") paired$pfs_event else paired$os_event
  # continuous x continuous
  r <- fit_int(tm, ev, paired$TTLL12_z, cd8)
  set.seed(20261223)
  hr_boot <- c()
  for (b in 1:1000) {
    idx <- sample(nrow(paired), nrow(paired), replace = TRUE)
    df <- data.frame(time = tm[idx], event = ev[idx],
                     tt = as.numeric(scale(paired$TTLL12_z[idx])),
                     score = as.numeric(scale(cd8[idx])),
                     pcscore = paired$pcscore[idx], iss_f = paired$iss_f[idx],
                     age = paired$age[idx], gender_f = paired$gender_f[idx],
                     site_f = paired$site_f[idx])
    ft <- tryCatch(coxph(Surv(time, event) ~ tt * score + pcscore + iss_f + age + gender_f + site_f,
                         data = df), error = function(e) NULL)
    if (!is.null(ft)) {
      ss <- summary(ft); nm <- grep(":", rownames(ss$coefficients), value = TRUE)[1]
      hr_boot <- c(hr_boot, ss$conf.int[nm, 1])
    }
  }
  cd8_rows[[length(cd8_rows) + 1]] <- data.frame(
    endpoint = ep, model = "continuous_TTLL12_x_CD8",
    n = r$n, int_HR = r$HR, lower = r$lower, upper = r$upper, p = r$p,
    ph_p = r$ph_p, bootstrap_HR_median = median(hr_boot, na.rm = TRUE),
    bootstrap_CI_low = unname(quantile(hr_boot, 0.025, na.rm = TRUE)),
    bootstrap_CI_high = unname(quantile(hr_boot, 0.975, na.rm = TRUE)),
    stringsAsFactors = FALSE)
  # categorical TTLL12 group
  rg <- tryCatch(fit_int(tm, ev, paired$TTLL12_z, cd8, paired$TTLL12_group),
                 error = function(e) NULL)
  if (!is.null(rg)) {
    cd8_rows[[length(cd8_rows) + 1]] <- data.frame(
      endpoint = ep, model = "TTLL12_group_x_CD8",
      n = rg$n, int_HR = rg$HR, lower = rg$lower, upper = rg$upper,
      p = rg$p, ph_p = rg$ph_p, bootstrap_HR_median = NA_real_,
      bootstrap_CI_low = NA_real_, bootstrap_CI_high = NA_real_,
      stringsAsFactors = FALSE)
  }
  # CD8 tertile high vs low x TTLL12 continuous
  cd8_tert <- cut(cd8, breaks = quantile(cd8, probs = 0:3 / 3),
                  include.lowest = TRUE, labels = c("Low", "Mid", "High"))
  sel <- cd8_tert %in% c("Low", "High")
  df2 <- data.frame(time = tm[sel], event = ev[sel],
                    tt = as.numeric(scale(paired$TTLL12_z[sel])),
                    grp = factor(cd8_tert[sel], levels = c("Low", "High")),
                    pcscore = paired$pcscore[sel], iss_f = paired$iss_f[sel],
                    age = paired$age[sel], gender_f = paired$gender_f[sel],
                    site_f = paired$site_f[sel])
  fit2 <- tryCatch(coxph(Surv(time, event) ~ tt * grp + pcscore + iss_f + age +
                         gender_f + site_f, data = df2),
                   error = function(e) NULL)
  if (!is.null(fit2)) {
    ss2 <- summary(fit2)
    iname2 <- grep(":", rownames(ss2$coefficients), value = TRUE)[1]
    cd8_rows[[length(cd8_rows) + 1]] <- data.frame(
      endpoint = ep, model = "CD8_Low_vs_High_x_TTLL12",
      n = ss2$n, int_HR = ss2$conf.int[iname2, 1],
      lower = ss2$conf.int[iname2, 3], upper = ss2$conf.int[iname2, 4],
      p = ss2$coefficients[iname2, 5],
      ph_p = tryCatch(cox.zph(fit2)$table[iname2, "p"], error = function(e) NA_real_),
      bootstrap_HR_median = NA_real_,
      bootstrap_CI_low = NA_real_, bootstrap_CI_high = NA_real_,
      stringsAsFactors = FALSE)
  }
}
cd8_df <- do.call(rbind, cd8_rows)
write.table(cd8_df, file.path(out, "deep_falsify_cd8_interaction.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- 5. granulocyte survival with PC spline + b2m ----------
pd <- pData(e$gset)
getcol <- function(df, nm) {
  cand <- c(paste0(nm, ":ch1"), nm)
  for (cc in cand) if (cc %in% colnames(df)) return(as.character(df[[cc]]))
  i <- grep(paste0("^", nm, "[:.]"), colnames(df))
  if (!length(i)) i <- grep(nm, colnames(df), fixed = TRUE)
  if (!length(i)) return(rep(NA_character_, nrow(df)))
  as.character(df[[i[1]]])
}
b2m <- suppressWarnings(as.numeric(getcol(pd, "b2m")))
base$b2m <- b2m[match(base$sample_id, pd$geo_accession)]
base$iss_f <- factor(base$iss, levels = c("I", "II", "III"))
base$gender_f <- factor(base$gender); base$site_f <- factor(base$site)
gran <- list(
  WBM_GRANULOPOIESIS = m_prog[base$sample_id, "GRANULOPOIESIS"],
  xCell_Eosinophils = m_xcell[base$sample_id, "Eosinophils"],
  xCell_Neutrophils = m_xcell[base$sample_id, "Neutrophils"],
  xCell_GMP = m_xcell[base$sample_id, "GMP"]
)
gran_rows <- list()
for (nm in names(gran)) {
  sc <- gran[[nm]]
  for (ep in c("PFS", "OS")) {
    tm <- if (ep == "PFS") base$pfs_time else base$os_time
    ev <- if (ep == "PFS") base$pfs_event else base$os_event
    df <- data.frame(time = tm, event = ev, score = as.numeric(scale(sc)),
                     pcscore = base$pcscore, b2m = base$b2m,
                     iss = base$iss_f, age = base$age,
                     gender = base$gender_f, site = base$site_f)
    ok <- complete.cases(df) & is.finite(df$time) & is.finite(df$event)
    df <- df[ok, ]
    fit0 <- coxph(Surv(time, event) ~ ns(pcscore, 3) + b2m + iss + age + gender + site,
                  data = df)
    fit1 <- coxph(Surv(time, event) ~ score + ns(pcscore, 3) + b2m + iss + age + gender + site,
                  data = df)
    s1 <- summary(fit1)
    c0 <- concordance(fit0)$concordance
    c1 <- concordance(fit1)$concordance
    lr_p <- tryCatch(anova(fit0, fit1, test = "LRT")$`Pr(>|Chi|)`[2], error = function(e) NA_real_)
    gran_rows[[length(gran_rows) + 1]] <- data.frame(
      score = nm, endpoint = ep, n = s1$n, events = sum(df$event),
      HR = s1$conf.int["score", 1], lower = s1$conf.int["score", 3],
      upper = s1$conf.int["score", 4], p = s1$coefficients["score", 5],
      base_c_index = c0, score_c_index = c1,
      delta_c_index = c1 - c0, LR_p = lr_p, stringsAsFactors = FALSE)
  }
}
gran_df <- do.call(rbind, gran_rows)
write.table(gran_df, file.path(out, "deep_falsify_granulocyte.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("Falsification checks written: robust pairs=", nrow(robust),
        "; shared-gene pairs=", nrow(shared_df),
        "; CD8 rows=", nrow(cd8_df), "; granulocyte rows=", nrow(gran_df))
