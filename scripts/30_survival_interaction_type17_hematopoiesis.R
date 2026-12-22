#!/usr/bin/env Rscript
# Directions 5/6/7:
#   5) TTLL12 x microenvironment Cox interaction screen (baseline paired 326)
#   6) Type17 marker program decomposition: gene-level Cox, sub-scores,
#      alternative Th17 signature, correlations with WBM programs
#   7) hematopoietic/biosynthetic programs vs CD138+ programs/labs
#
# Outputs (results/tables/):
#   deep_interaction_cox.tsv
#   deep_survival_new_scores.tsv
#   deep_type17_gene_cox.tsv
#   deep_type17_program_corr.tsv
#   deep_type17_gene_program_corr.tsv
#   deep_type17_subscores.tsv
#   deep_type17_adjusted.tsv
#   deep_hematopoiesis_cross.tsv
#   deep_hematopoiesis_lab_corr.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages({
  library(Biobase)
  library(survival)
})

cur <- file.path(root, "data", "curated")
out <- file.path(root, "results", "tables")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw_immune <- Sys.getenv("TTLL12_IMMUNE_DIR", file.path(root, "data", "raw", "immune"))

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
paired$TTLL12_expr <- cd$TTLL12_expr[match(paired$PC_geo_accession, cd$sample_id)]
paired$TTLL12_z <- cd$TTLL12_z[match(paired$PC_geo_accession, cd$sample_id)]
paired$TTLL12_group <- factor(paired$TTLL12_group, levels = c("Low", "High"))
paired$iss_f <- factor(paired$iss, levels = c("I", "II", "III"))
paired$gender_f <- factor(paired$gender)
paired$site_f <- factor(paired$site)
stopifnot(nrow(paired) == 326L, !anyNA(paired$TTLL12_z))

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
  WBM_program = align_mat(m_prog, paired$sample_id),
  MCPcounter = align_mat(m_mcp, paired$sample_id),
  xCell = align_mat(m_xcell, paired$sample_id),
  EPIC = align_mat(m_epic, paired$sample_id),
  quanTIseq = align_mat(m_quan, paired$sample_id),
  CIBERSORT = align_mat(cib_mat, paired$sample_id),
  marker28_ssGSEA = align_mat(m_28, paired$sample_id),
  marker29_ssGSEA = align_mat(m_29, paired$sample_id)
)

# ---- 5. TTLL12 x microenvironment interaction Cox screen ----
cox_int <- function(time, event, tt, score, dat) {
  df <- data.frame(time = time, event = event, ttll12 = tt, score = score,
                   iss = dat$iss_f, age = dat$age, gender = dat$gender_f,
                   site = dat$site_f)
  ok <- complete.cases(df) & is.finite(df$time) & is.finite(df$event)
  if (sum(ok) < 50 || length(unique(df$score[ok])) < 2) return(NULL)
  df <- df[ok, ]
  fit0 <- tryCatch(coxph(Surv(time, event) ~ ttll12 + score + iss + age + gender + site,
                         data = df), error = function(e) NULL)
  fit1 <- tryCatch(coxph(Surv(time, event) ~ ttll12 * score + iss + age + gender + site,
                         data = df), error = function(e) NULL)
  if (is.null(fit0) || is.null(fit1)) return(NULL)
  s <- summary(fit1)
  int_name <- grep(":", rownames(s$coefficients), value = TRUE)
  if (!length(int_name)) return(NULL)
  int_name <- int_name[1]
  lr_p <- tryCatch(anova(fit0, fit1, test = "LRT")$`Pr(>|Chi|)`[2], error = function(e) NA_real_)
  ci <- s$conf.int
  # C-index (complete cases in df)
  n <- nrow(df); ev <- sum(df$event)
  cidx <- tryCatch(concordance(fit1)$concordance, error = function(e) NA_real_)
  data.frame(n = n, events = ev,
             int_HR = ci[int_name, "exp(coef)"],
             int_lower = ci[int_name, "lower .95"],
             int_upper = ci[int_name, "upper .95"],
             int_p = s$coefficients[int_name, "Pr(>|z|)"],
             LR_p = lr_p,
             ttll12_main_HR = ci["ttll12", "exp(coef)"],
             ttll12_main_p = s$coefficients["ttll12", "Pr(>|z|)"],
             score_main_HR = ci["score", "exp(coef)"],
             score_main_p = s$coefficients["score", "Pr(>|z|)"],
             c_index = cidx, stringsAsFactors = FALSE)
}
int_rows <- list()
uni_rows <- list()
for (meth in names(method_mats)) {
  mat <- method_mats[[meth]]
  for (ft in colnames(mat)) {
    for (ep in c("OS", "PFS")) {
      tm <- if (ep == "OS") paired$os_time else paired$pfs_time
      ev <- if (ep == "OS") paired$os_event else paired$pfs_event
      cm <- cox_int(tm, ev, paired$TTLL12_z, mat[, ft], paired)
      if (!is.null(cm)) {
        int_rows[[length(int_rows) + 1]] <- cbind(
          data.frame(method = meth, feature = ft, endpoint = ep,
                     stringsAsFactors = FALSE), cm)
      }
      # univariate survival for new WBM/deconv features
      if (meth %in% c("WBM_program", "MCPcounter", "xCell", "EPIC", "quanTIseq")) {
        df <- data.frame(time = tm, event = ev, score = mat[, ft],
                         iss = paired$iss_f, age = paired$age,
                         gender = paired$gender_f, site = paired$site_f)
        ok <- complete.cases(df) & is.finite(df$score)
        if (sum(ok) < 50 || length(unique(df$score[ok])) < 2) next
        fit <- tryCatch(coxph(Surv(time, event) ~ scale(score), data = df[ok, ]),
                        error = function(e) NULL)
        if (!is.null(fit)) {
          s <- summary(fit)
          uni_rows[[length(uni_rows) + 1]] <- data.frame(
            method = meth, feature = ft, endpoint = ep, n = s$n,
            events = sum(df$event[ok]), HR = s$conf.int[1, 1],
            lower = s$conf.int[1, 3], upper = s$conf.int[1, 4],
            p = s$coefficients[1, 5], stringsAsFactors = FALSE)
        }
      }
    }
  }
}
inter <- do.call(rbind, int_rows)
inter$fdr <- ave(inter$int_p, inter$method, inter$endpoint,
                 FUN = function(p) { r <- rep(NA_real_, length(p)); ok <- !is.na(p); r[ok] <- p.adjust(p[ok], "BH"); r })
inter$lr_fdr <- ave(inter$LR_p, inter$method, inter$endpoint,
                    FUN = function(p) { r <- rep(NA_real_, length(p)); ok <- !is.na(p); r[ok] <- p.adjust(p[ok], "BH"); r })
inter <- inter[order(inter$int_p), ]
write.table(inter, file.path(out, "deep_interaction_cox.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
uni <- do.call(rbind, uni_rows)
uni$fdr <- ave(uni$p, uni$method, uni$endpoint,
               FUN = function(p) { r <- rep(NA_real_, length(p)); ok <- !is.na(p); r[ok] <- p.adjust(p[ok], "BH"); r })
uni <- uni[order(uni$p), ]
write.table(uni, file.path(out, "deep_survival_new_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 6. Type17 decomposition ----
t17z <- m_28[, "Type 17 T helper cell"]
t17 <- t17z[base$sample_id]
marker <- read.delim(file.path(cur, "wbm_type17_marker_expr_z.tsv"),
                     check.names = FALSE, stringsAsFactors = FALSE)
marker <- marker[match(base$sample_id, marker$sample_id), ]
mz <- data.matrix(marker[, -1, drop = FALSE])
# gene-level Cox
gene_rows <- list()
for (gene in colnames(mz)) {
  sc <- mz[, gene]
  for (ep in c("OS", "PFS")) {
    tm <- if (ep == "OS") base$os_time else base$pfs_time
    ev <- if (ep == "OS") base$os_event else base$pfs_event
    fit <- tryCatch(coxph(Surv(tm, ev) ~ scale(sc)), error = function(e) NULL)
    if (!is.null(fit)) {
      s <- summary(fit)
      gene_rows[[length(gene_rows) + 1]] <- data.frame(
        gene = gene, endpoint = ep, HR = s$conf.int[1, 1],
        lower = s$conf.int[1, 3], upper = s$conf.int[1, 4],
        p = s$coefficients[1, 5], stringsAsFactors = FALSE)
    }
  }
}
gene_cox <- do.call(rbind, gene_rows)
gene_cox$fdr <- ave(gene_cox$p, gene_cox$endpoint,
                    FUN = function(p) p.adjust(p, "BH"))
gene_cox <- gene_cox[order(gene_cox$p), ]
write.table(gene_cox, file.path(out, "deep_type17_gene_cox.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# correlation of Type17 with WBM programs/deconv methods (baseline 354/326)
all_methods <- list(
  WBM_program = m_prog[base$sample_id, , drop = FALSE],
  MCPcounter = m_mcp[base$sample_id, , drop = FALSE],
  xCell = m_xcell[base$sample_id, , drop = FALSE],
  EPIC = m_epic[base$sample_id, , drop = FALSE],
  quanTIseq = m_quan[base$sample_id, , drop = FALSE],
  CIBERSORT = align_mat(cib_mat, base$sample_id),
  marker28 = m_28[base$sample_id, , drop = FALSE]
)
prog_corr <- list()
for (meth in names(all_methods)) {
  mat <- all_methods[[meth]]
  for (ft in colnames(mat)) {
    x <- mat[, ft]; ok <- is.finite(x) & is.finite(t17)
    if (sum(ok) < 20) next
    ct <- suppressWarnings(cor.test(x[ok], t17[ok], method = "spearman"))
    prog_corr[[length(prog_corr) + 1]] <- data.frame(
      method = meth, feature = ft, n = sum(ok), rho = unname(ct$estimate),
      p = ct$p.value, stringsAsFactors = FALSE)
  }
}
prog_corr <- do.call(rbind, prog_corr)
prog_corr$fdr <- ave(prog_corr$p, prog_corr$method,
                     FUN = function(p) p.adjust(p, "BH"))
prog_corr <- prog_corr[order(prog_corr$p), ]
write.table(prog_corr, file.path(out, "deep_type17_program_corr.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# gene x WBM program correlations (baseline 354)
gp_rows <- list()
for (gene in colnames(mz)) for (prog in colnames(m_prog)) {
  x <- mz[, gene]; y <- m_prog[base$sample_id, prog]
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 20) next
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
  gp_rows[[length(gp_rows) + 1]] <- data.frame(
    gene = gene, program = prog, n = sum(ok), rho = unname(ct$estimate),
    p = ct$p.value, stringsAsFactors = FALSE)
}
gp <- do.call(rbind, gp_rows)
gp$fdr <- p.adjust(gp$p, "BH")
gp <- gp[order(gp$p), ]
write.table(gp, file.path(out, "deep_type17_gene_program_corr.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# sub-scores: IL17 core vs non-IL17; alternative Th17 signature
il17_core <- c("IL17A", "IL17F", "IL17C", "IL17RA", "IL17RC", "IL17RE", "IL23A", "CD40")
core <- intersect(il17_core, colnames(mz))
noncore <- setdiff(colnames(mz), core)
subscore <- data.frame(
  sample_id = base$sample_id,
  Type17_all = rowMeans(mz),
  Type17_IL17_core = rowMeans(mz[, core, drop = FALSE]),
  Type17_nonIL17 = rowMeans(mz[, noncore, drop = FALSE])
)
# short names
names(subscore)[2:4] <- c("Type17_all25", "IL17_core8", "nonIL17_17")
sub_rows <- list()
for (sc_name in names(subscore)[-1]) {
  sc <- subscore[[sc_name]]
  for (ep in c("OS", "PFS")) {
    tm <- if (ep == "OS") base$os_time else base$pfs_time
    ev <- if (ep == "OS") base$os_event else base$pfs_event
    fit <- coxph(Surv(tm, ev) ~ scale(sc))
    s <- summary(fit)
    sub_rows[[length(sub_rows) + 1]] <- data.frame(
      score = sc_name, endpoint = ep, HR = s$conf.int[1, 1],
      lower = s$conf.int[1, 3], upper = s$conf.int[1, 4],
      p = s$coefficients[1, 5], stringsAsFactors = FALSE)
  }
}
# alternative Th17 signature expression
e <- new.env(); suppressWarnings(load(file.path(raw_immune, ".RData"), envir = e))
expr <- as.matrix(e$exprSet)
alt_genes <- c("RORC", "RORB", "IL17A", "IL17F", "IL22", "IL23R", "CCR6", "CCR4",
               "BATF", "AHR", "STAT3")
alt_genes <- intersect(alt_genes, rownames(expr))
zalt <- t(scale(t(expr[alt_genes, base$sample_id, drop = FALSE])))
alt_score <- colMeans(zalt, na.rm = TRUE)
for (ep in c("OS", "PFS")) {
  tm <- if (ep == "OS") base$os_time else base$pfs_time
  ev <- if (ep == "OS") base$os_event else base$pfs_event
  fit <- coxph(Surv(tm, ev) ~ scale(alt_score))
  s <- summary(fit)
  sub_rows[[length(sub_rows) + 1]] <- data.frame(
    score = "alt_Th17_11genes", endpoint = ep, HR = s$conf.int[1, 1],
    lower = s$conf.int[1, 3], upper = s$conf.int[1, 4],
    p = s$coefficients[1, 5], stringsAsFactors = FALSE)
}
subs <- do.call(rbind, sub_rows)
write.table(subs, file.path(out, "deep_type17_subscores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Type17 adjusted for hematopoiesis/myeloid composites (baseline 354)
myeloid_names <- intersect(c("MYELOID_LEUKOCYTE_MEDIATED_IMMUNITY", "GRANULOCYTE_DIFFERENTIATION",
                             "GRANULOCYTE_MIGRATION", "NICHE_INFLAMMATORY"), colnames(m_prog))
hem_names <- intersect(c("ERYTHROPOIESIS", "GRANULOPOIESIS", "MEGAKARYOCYTE",
                         "HEMATOPOIETIC_PAN", "HEMOGLOBIN_METABOLIC_PROCESS",
                         "HEME_BIOSYNTHESIS", "IRON_HEME"), colnames(m_prog))
wt <- m_prog[base$sample_id, , drop = FALSE]
comp <- data.frame(
  myeloid_prog = rowMeans(wt[, myeloid_names, drop = FALSE]),
  heme_prog = rowMeans(wt[, hem_names, drop = FALSE]),
  Type17 = t17
)
adj_rows <- list()
for (ep in c("OS", "PFS")) {
  tm <- if (ep == "OS") base$os_time else base$pfs_time
  ev <- if (ep == "OS") base$os_event else base$pfs_event
  for (mdl in c("Type17", "Type17+myeloid", "Type17+heme", "Type17+myeloid+heme")) {
    if (mdl == "Type17") fit <- coxph(Surv(tm, ev) ~ scale(Type17), data = comp)
    if (mdl == "Type17+myeloid") fit <- coxph(Surv(tm, ev) ~ scale(Type17) + scale(myeloid_prog), data = comp)
    if (mdl == "Type17+heme") fit <- coxph(Surv(tm, ev) ~ scale(Type17) + scale(heme_prog), data = comp)
    if (mdl == "Type17+myeloid+heme") fit <- coxph(Surv(tm, ev) ~ scale(Type17) + scale(myeloid_prog) + scale(heme_prog), data = comp)
    s <- summary(fit)
    adj_rows[[length(adj_rows) + 1]] <- data.frame(
      endpoint = ep, model = mdl, n = s$n,
      HR_Type17 = s$conf.int[1, 1], lower = s$conf.int[1, 3],
      upper = s$conf.int[1, 4], p = s$coefficients[1, 5],
      stringsAsFactors = FALSE)
  }
}
adj <- do.call(rbind, adj_rows)
write.table(adj, file.path(out, "deep_type17_adjusted.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 7. hematopoiesis/biosynthesis cross-compartment and lab correlations ----
cross <- read.delim(file.path(out, "deep_cross_compartment_corr.tsv"),
                    check.names = FALSE, stringsAsFactors = FALSE)
hem_prog <- unique(c(grep("HEMATOPOIETIC|GRANULOPOIESIS|ERYTHROPOIESIS|MEGAKARYOCYTE|HEMOGLOBIN|HEME|IRON_HEME|PURINE|GLUTAMINE|AMINO_ACID|GLYCOLYSIS|OXIDATIVE", colnames(m_prog), value = TRUE)))
hem <- cross[cross$wbm_program %in% hem_prog, ]
write.table(hem, file.path(out, "deep_hematopoiesis_cross.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# labs
pd <- pData(e$gset)
getcol <- function(df, nm) {
  cand <- c(paste0(nm, ":ch1"), nm)
  for (cc in cand) if (cc %in% colnames(df)) return(as.character(df[[cc]]))
  i <- grep(paste0("^", nm, "[:.]"), colnames(df))
  if (!length(i)) i <- grep(nm, colnames(df), fixed = TRUE)
  if (!length(i)) return(rep(NA_character_, nrow(df)))
  as.character(df[[i[1]]])
}
labs <- data.frame(
  sample_id = pd$geo_accession,
  albumin = suppressWarnings(as.numeric(getcol(pd, "albumin"))),
  b2m = suppressWarnings(as.numeric(getcol(pd, "b2m"))),
  ldh = suppressWarnings(as.numeric(getcol(pd, "ldh"))),
  stringsAsFactors = FALSE
)
labs_b <- labs[match(base$sample_id, labs$sample_id), ]
lab_rows <- list()
for (prog in hem_prog) {
  x <- m_prog[base$sample_id, prog]
  for (lab in c("albumin", "b2m", "ldh")) {
    y <- labs_b[[lab]]; ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 20) next
    ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman"))
    lab_rows[[length(lab_rows) + 1]] <- data.frame(
      program = prog, lab = lab, n = sum(ok), rho = unname(ct$estimate),
      p = ct$p.value, stringsAsFactors = FALSE)
  }
}
lab_df <- do.call(rbind, lab_rows)
lab_df$fdr <- p.adjust(lab_df$p, "BH")
lab_df <- lab_df[order(lab_df$p), ]
write.table(lab_df, file.path(out, "deep_hematopoiesis_lab_corr.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("Interaction/Type17/hematopoiesis analysis written. Interaction rows: ", nrow(inter),
        "; univariate rows: ", nrow(uni), "; Type17 gene cox rows: ", nrow(gene_cox))
