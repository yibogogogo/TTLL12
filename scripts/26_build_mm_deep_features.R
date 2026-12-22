#!/usr/bin/env Rscript
# Build extended tumor/WBM microenvironment features for the full Astra-plan analysis:
#   - CD138+ programs: existing 17 GSVA pathways + selected MSigDB C2/C5 programs + TTLL12
#   - WBM programs: selected MSigDB immune/stromal/hematopoiesis/metabolism programs
#     + curated MM niche marker panels
#   - WBM orthogonal methods: MCP-counter marker score, xCell-signature raw ssGSEA
#     (proxy, no spillover calibration), EPIC-reference marker score (proxy),
#     quanTIseq TIL10 signature ssGSEA (proxy)
#   - approximate Danziger-style tumor subtraction (paired CD138+ / CIB Plasma
#     fraction) and PC-score residualized scores
#   - ligand-receptor cross-compartment correlations; field/PC audits
#
# Inputs (not committed; set TTLL12_IMMUNE_DIR and TTLL12_SURVIVAL_DIR):
#   immune/.RData (GSE136324 pData + exprSet; GSE136337 pdata_136337; df_group)
#   survival/data_OS_136337.Rdata (GSE136337 CD138+ expression + TTLL12)
#   GSVA/c2.all.v2025.1.Hs.symbols.gmt, GSVA/c5.all.v2025.1.Hs.symbols.gmt
#   curated signature files from public packages:
#     mcp_counter_genes.tsv, xcell_signatures.rds, epic_signature_genes.rds,
#     quantiseq_til10_signature.tsv
#
# Outputs: data/curated/cd138_programs_z.tsv, wbm_program_scores_z.tsv,
# wbm_mcpcounter_z.tsv, wbm_xcell_z.tsv, wbm_epic_z.tsv, wbm_quantiseq_z.tsv,
# wbm_program_pc_residual_z.tsv, wbm_tumor_subtracted_program_z.tsv,
# wbm_extended_samples.tsv, wbm_lr_corr.tsv, wbm_audit.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(Biobase)
})

cur <- file.path(root, "data", "curated")
raw_immune <- Sys.getenv("TTLL12_IMMUNE_DIR", file.path(root, "data", "raw", "immune"))
raw_surv <- Sys.getenv("TTLL12_SURVIVAL_DIR", file.path(root, "data", "raw", "survival"))

# ---------- helpers ----------
read_gmt <- function(file) {
  z <- readLines(file, warn = FALSE)
  parts <- strsplit(z, "\t")
  sets <- lapply(parts, function(x) unique(x[-c(1, 2)]))
  names(sets) <- vapply(parts, `[`, character(1), 1)
  sets
}
getcol <- function(df, nm) {
  cand <- c(paste0(nm, ":ch1"), nm)
  for (cc in cand) if (cc %in% colnames(df)) return(as.character(df[[cc]]))
  i <- grep(paste0("^", nm, "[:.]"), colnames(df))
  if (!length(i)) i <- grep(nm, colnames(df), fixed = TRUE)
  if (!length(i)) return(rep(NA_character_, nrow(df)))
  as.character(df[[i[1]]])
}
# custom weighted ECDF ssGSEA; empirically validated against old GSVA (r=1)
score_ssgsea <- function(expr, sets, alpha = 0.25) {
  N <- nrow(expr)
  R <- apply(expr, 2, rank, ties.method = "average")
  rownames(R) <- rownames(expr)
  W <- R^alpha
  tw <- colSums(W)
  twr <- colSums(W * (N - R + 1))
  out <- sapply(sets, function(set) {
    set <- intersect(set, rownames(R))
    if (length(set) < 1) return(rep(NA_real_, ncol(R)))
    Win <- W[set, , drop = FALSE]
    Rin <- R[set, , drop = FALSE]
    Sin <- colSums(Win)
    num_in <- colSums(Win * (N - Rin + 1))
    -(num_in / Sin - (twr - num_in) / (tw - Sin))
  })
  rownames(out) <- colnames(expr)
  out
}
std_base <- function(mat, base_ids) {
  mu <- colMeans(mat[base_ids, , drop = FALSE], na.rm = TRUE)
  s <- apply(mat[base_ids, , drop = FALSE], 2, sd, na.rm = TRUE)
  out <- sweep(sweep(mat, 2, mu, "-"), 2, s, "/")
  out[, !is.finite(colMeans(out, na.rm = TRUE)) | s == 0] <- NA
  out
}
write_z <- function(mat, file) {
  write.table(data.frame(sample_id = rownames(mat), mat, check.names = FALSE),
              file.path(cur, file), sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---------- load WBM and CD138+ data ----------
e <- new.env()
suppressWarnings(load(file.path(raw_immune, ".RData"), envir = e))
pd_wbm <- pData(e$gset)
expr_wbm <- as.matrix(e$exprSet)
stopifnot(identical(rownames(pd_wbm), colnames(expr_wbm)))
wbm_meta <- read.delim(file.path(cur, "wbm_samples.tsv"), check.names = FALSE,
                       stringsAsFactors = FALSE)
base_ids <- wbm_meta$sample_id[wbm_meta$is_baseline]

e2 <- new.env()
load(file.path(raw_surv, "data_OS_136337.Rdata"), envir = e2)
d337 <- e2$data_OS_136337
expr_cd <- t(as.matrix(d337[, -(1:3)]))
colnames(expr_cd) <- d337$ID
p337 <- e$pdata_136337
pid337 <- trimws(sub("fnpatid:", "", getcol(p337, "fnpatid")))
names(pid337) <- p337$geo_accession
cd138_patient <- unname(pid337[d337$ID])
stopifnot(!anyNA(cd138_patient))
# group from saved GSVA classification table
ge <- new.env(); suppressWarnings(load("/media/yibo/sdb2/TTLL12/immune/GSVA136337分类表.Rdata", envir = ge))
if (exists("df_group", envir = ge)) {
  dfg <- ge$df_group
  if (!is.null(rownames(dfg)) && all(d337$ID %in% rownames(dfg))) {
    cd138_group <- as.character(dfg[d337$ID, "TTLL12_group"])
  } else {
    cd138_group <- as.character(dfg[match(d337$ID, rownames(dfg)), "TTLL12_group"])
  }
} else {
  cd138_group <- rep(NA_character_, nrow(d337))
}
# fallback if classification not matched
if (all(is.na(cd138_group))) {
  ig <- e$immunegroup
  m <- match(d337$ID, ig$geo_accession)
  cd138_group <- as.character(ig$TTLL12_group[m])
}
ttll12 <- as.numeric(d337$TTLL12)

c2 <- read_gmt("/media/yibo/sdb2/TTLL12/GSVA/c2.all.v2025.1.Hs.symbols.gmt")
c5 <- read_gmt("/media/yibo/sdb2/TTLL12/GSVA/c5.all.v2025.1.Hs.symbols.gmt")
gmt_all <- c(c2, c5)

# ---------- CD138+ programs ----------
cd_extra_terms <- c(
  "GOBP_PURINE_NUCLEOTIDE_BIOSYNTHETIC_PROCESS",
  "GOBP_GLUTAMINE_METABOLIC_PROCESS",
  "GOBP_AMINO_ACID_METABOLIC_PROCESS",
  "GOBP_CELL_CYCLE",
  "GOBP_DNA_REPLICATION",
  "GOBP_PLASMA_CELL_DIFFERENTIATION",
  "GOBP_IMMUNOGLOBULIN_PRODUCTION",
  "GOBP_RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS",
  "GOBP_RIBOSOME_BIOGENESIS",
  "GOBP_RNA_PROCESSING",
  "GOBP_RRNA_PROCESSING",
  "REACTOME_HEME_BIOSYNTHESIS",
  "GOBP_HEMOGLOBIN_METABOLIC_PROCESS"
)
cd_extra_terms <- cd_extra_terms[cd_extra_terms %in% names(gmt_all)]
sets_cd_extra <- gmt_all[cd_extra_terms]
cd_extra <- score_ssgsea(expr_cd, sets_cd_extra)
colnames(cd_extra) <- paste0("CD_", colnames(cd_extra))
# existing 17 GSVA scores
gsva_sel <- read.delim(file.path(cur, "gsva_ttll12_gse136337_selected_pathway_scores.tsv"),
                       check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(d337$ID %in% gsva_sel$sample_id))
gmat <- as.matrix(gsva_sel[match(d337$ID, gsva_sel$sample_id), -(1:2), drop = FALSE])
colnames(gmat) <- paste0("GSVA_", colnames(gmat))
cd_mat <- cbind(gmat, cd_extra)
cd_mat_z <- scale(cd_mat) # all 426 baseline; scale columns
rownames(cd_mat_z) <- d337$ID
cd_df <- data.frame(
  sample_id = d337$ID,
  patient_id = cd138_patient,
  TTLL12_expr = ttll12,
  TTLL12_z = as.numeric(scale(ttll12)),
  TTLL12_group = cd138_group,
  cd_mat_z,
  check.names = FALSE
)
write.table(cd_df, file.path(cur, "cd138_programs_z.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- WBM programs: MSigDB terms + curated niche panels ----------
wbm_terms <- c(
  "REACTOME_INTERFERON_GAMMA_SIGNALING",
  "GOBP_RESPONSE_TO_TYPE_I_INTERFERON",
  "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION",
  "GOBP_T_CELL_MEDIATED_CYTOTOXICITY",
  "GOBP_MYELOID_LEUKOCYTE_MEDIATED_IMMUNITY",
  "GOBP_INFLAMMATORY_RESPONSE",
  "GOBP_GRANULOCYTE_DIFFERENTIATION",
  "GOBP_GRANULOCYTE_MIGRATION",
  "GOBP_ERYTHROCYTE_DEVELOPMENT",
  "GOBP_MEGAKARYOCYTE_DIFFERENTIATION",
  "GOBP_HEMATOPOIETIC_STEM_CELL_DIFFERENTIATION",
  "KEGG_HEMATOPOIETIC_CELL_LINEAGE",
  "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION",
  "GOBP_CELL_MATRIX_ADHESION",
  "GOBP_OSTEOCLAST_DIFFERENTIATION",
  "GOBP_OSTEOBLAST_DIFFERENTIATION",
  "GOBP_SPROUTING_ANGIOGENESIS",
  "REACTOME_CELLULAR_RESPONSE_TO_HYPOXIA",
  "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION",
  "KEGG_JAK_STAT_SIGNALING_PATHWAY",
  "KEGG_CHEMOKINE_SIGNALING_PATHWAY",
  "REACTOME_SIGNALING_BY_INTERLEUKINS",
  "REACTOME_IL_6_TYPE_CYTOKINE_RECEPTOR_LIGAND_INTERACTIONS",
  "GOBP_PURINE_NUCLEOTIDE_BIOSYNTHETIC_PROCESS",
  "GOBP_GLUTAMINE_METABOLIC_PROCESS",
  "GOBP_AMINO_ACID_METABOLIC_PROCESS",
  "KEGG_GLYCOLYSIS_GLUCONEOGENESIS",
  "KEGG_OXIDATIVE_PHOSPHORYLATION",
  "GOBP_HEMOGLOBIN_METABOLIC_PROCESS",
  "REACTOME_HEME_BIOSYNTHESIS",
  "GOBP_CELL_CYCLE",
  "GOBP_DNA_REPLICATION"
)
wbm_terms <- wbm_terms[wbm_terms %in% names(gmt_all)]
sets_wbm <- gmt_all[wbm_terms]
# curated niche/hematopoiesis panels (exploratory marker panels)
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
# rename MSigDB WBM programs with shorter labels (keep exact term in parentheses in docs)
names(sets_wbm) <- sub("^GOBP_|^GOCC_|^GOMF_|^KEGG_|^REACTOME_", "", names(sets_wbm))
# ensure no name collision with custom panels
stopifnot(length(intersect(names(sets_wbm), names(custom_panels))) == 0)
all_wbm_sets <- c(sets_wbm, custom_panels)
wbm_scores <- score_ssgsea(expr_wbm, all_wbm_sets)
# standardize baseline
wbm_scores_z <- std_base(wbm_scores, base_ids)
write_z(wbm_scores_z, "wbm_program_scores_z.tsv")

# ---------- orthogonal marker/signature methods ----------
# MCP-counter: mean log2 expression of marker genes per population
mcp <- read.delim(file.path(cur, "mcp_counter_genes.tsv"), check.names = FALSE,
                  stringsAsFactors = FALSE)
mc_names <- colnames(mcp)
gene_col <- mc_names[1]; pop_col <- mc_names[grep("Cell population", mc_names)[1]]
mcp_sets <- split(as.character(mcp[[gene_col]]), as.character(mcp[[pop_col]]))
mcp_sets <- lapply(mcp_sets, function(z) unique(z[!is.na(z) & z != ""]))
mcp_scores <- sapply(mcp_sets, function(g) {
  g <- intersect(g, rownames(expr_wbm))
  if (!length(g)) return(rep(NA_real_, ncol(expr_wbm)))
  colMeans(expr_wbm[g, , drop = FALSE], na.rm = TRUE)
})
rownames(mcp_scores) <- colnames(expr_wbm)
write_z(std_base(mcp_scores, base_ids), "wbm_mcpcounter_z.tsv")

# xCell signatures: raw ssGSEA per signature, average per cell type (proxy;
# no spillover / transform calibration)
xcell_sig <- readRDS(file.path(cur, "xcell_signatures.rds"))
xcell_scores <- score_ssgsea(expr_wbm, xcell_sig)
ct <- sub("%.*", "", colnames(xcell_scores))
xcell_cell <- sapply(unique(ct), function(cl) rowMeans(xcell_scores[, ct == cl, drop = FALSE]))
write_z(std_base(xcell_cell, base_ids), "wbm_xcell_z.tsv")

# EPIC reference marker proxy: top 100 cell-type-specific reference genes
epic_sig <- readRDS(file.path(cur, "epic_signature_genes.rds"))
epic_scores <- score_ssgsea(expr_wbm, epic_sig)
write_z(std_base(epic_scores, base_ids), "wbm_epic_z.tsv")

# quanTIseq TIL10 signature proxy (ssGSEA)
q <- read.delim(file.path(cur, "quantiseq_til10_signature.tsv"), check.names = FALSE,
                stringsAsFactors = FALSE)
q_sets <- lapply(q[-(1)], function(v) unique(as.character(v)[!is.na(v) & v != "" & v != "0"]))
q_scores <- score_ssgsea(expr_wbm, q_sets)
write_z(std_base(q_scores, base_ids), "wbm_quantiseq_z.tsv")

# ---------- PC-residualized WBM programs (baseline all 354) ----------
base_meta <- read.delim(file.path(cur, "wbm_baseline_samples.tsv"),
                        check.names = FALSE, stringsAsFactors = FALSE)
base_ids2 <- base_meta$sample_id
pc <- base_meta$pcscore
resid <- sapply(colnames(wbm_scores_z), function(ft) {
  y <- wbm_scores_z[base_ids2, ft]
  ok <- is.finite(y) & is.finite(pc)
  r <- rep(NA_real_, length(y))
  if (sum(ok) > 5) r[ok] <- residuals(lm(y[ok] ~ pc[ok]))
  r
})
rownames(resid) <- base_ids2
write.table(data.frame(sample_id = base_ids2, resid, check.names = FALSE),
            file.path(cur, "wbm_program_pc_residual_z.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- approximate Danziger-style tumor subtraction (paired baseline 326) ----------
cib <- read.delim(file.path(cur, "wbm_cibersort_scores.tsv"), check.names = FALSE,
                  stringsAsFactors = FALSE)
pairs <- read.delim(file.path(cur, "immune_baseline_pairs.tsv"), check.names = FALSE,
                    stringsAsFactors = FALSE)
common_genes <- intersect(rownames(expr_wbm), rownames(expr_cd))
common_samples <- intersect(pairs$BM_geo_accession, colnames(expr_wbm))
pairs2 <- pairs[pairs$BM_geo_accession %in% common_samples, ]
# map PC geo to CD138 expression; pairs PC_geo_accession = GSE136337 sample IDs
pairs2$PC_geo_accession <- as.character(pairs2$PC_geo_accession)
pairs2 <- pairs2[pairs2$PC_geo_accession %in% colnames(expr_cd), ]
fvec <- cib$`Plasma cells`[match(pairs2$BM_geo_accession, cib$sample_id)]
# use only samples with finite f
ok <- is.finite(fvec) & fvec > 0 & fvec < 1
pairs2 <- pairs2[ok, ]; fvec <- fvec[ok]
W <- expr_wbm[common_genes, pairs2$BM_geo_accession, drop = FALSE]
P <- expr_cd[common_genes, pairs2$PC_geo_accession, drop = FALSE]
# convert log2 -> linear, subtract f * CD138+ linear, clamp, log2
Wlin <- pmax(2^W - 1, 0)
Plin <- pmax(2^P - 1, 0)
pseudo <- log2(pmax(Wlin - sweep(Plin, 2, fvec, "*"), 0) + 1)
colnames(pseudo) <- pairs2$BM_geo_accession
pseudo_scores <- score_ssgsea(pseudo, all_wbm_sets)
pseudo_z <- std_base(pseudo_scores, colnames(pseudo))
write_z(pseudo_z, "wbm_tumor_subtracted_program_z.tsv")

# Re-run immune marker scores on the approximate pseudo-CD138- profiles
genesets28 <- e$genesets
sets28 <- lapply(seq_len(nrow(genesets28)), function(i) {
  v <- as.character(unlist(genesets28[i, -1]))
  unique(v[!is.na(v) & v != "" & v != "NA"])
})
names(sets28) <- as.character(genesets28[[1]])
pseudo28 <- score_ssgsea(pseudo, sets28)
write_z(std_base(pseudo28, colnames(pseudo)),
        "wbm_tumor_subtracted_immune28_z.tsv")
pseudo_mcp <- sapply(mcp_sets, function(g) {
  g <- intersect(g, rownames(pseudo))
  if (!length(g)) return(rep(NA_real_, ncol(pseudo)))
  colMeans(pseudo[g, , drop = FALSE], na.rm = TRUE)
})
rownames(pseudo_mcp) <- colnames(pseudo)
write_z(std_base(pseudo_mcp, rownames(pseudo_mcp)),
        "wbm_tumor_subtracted_mcpcounter_z.tsv")

# ---------- ligand-receptor cross-compartment correlations (baseline paired) ----------
lr <- list(
  c("CXCL12", "CXCR4"), c("IL6", "IL6R"), c("IL6", "IL6ST"),
  c("TNFSF13", "TNFRSF17"), c("TNFSF13", "TNFRSF13B"),
  c("TNFSF13B", "TNFRSF17"), c("TNFSF13B", "TNFRSF13B"),
  c("VCAM1", "ITGA4"), c("VCAM1", "ITGB1"), c("IGF1", "IGF1R"),
  c("HGF", "MET"), c("JAG1", "NOTCH1"), c("JAG2", "NOTCH1")
)
keep <- pairs2$BM_geo_accession
lr_out <- do.call(rbind, lapply(lr, function(pp) {
  lig <- pp[1]; rec <- pp[2]
  if (!lig %in% rownames(expr_wbm) || !rec %in% rownames(expr_cd)) return(NULL)
  x <- as.numeric(expr_wbm[lig, keep]); y <- as.numeric(expr_cd[rec, pairs2$PC_geo_accession])
  ok2 <- is.finite(x) & is.finite(y)
  ct <- suppressWarnings(cor.test(x[ok2], y[ok2], method = "spearman"))
  data.frame(ligand = lig, receptor = rec, n = sum(ok2),
             rho = unname(ct$estimate), p = ct$p.value,
             stringsAsFactors = FALSE)
}))
write.table(lr_out, file.path(cur, "wbm_lr_corr.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---------- audit tables ----------
pd_all <- pd_wbm
audit_rows <- list()
add_audit <- function(section, metric, value, note = "") {
  audit_rows[[length(audit_rows) + 1]] <<- data.frame(
    section = section, metric = metric, value = as.character(value),
    note = note, stringsAsFactors = FALSE)
}
# PFS fields
pfs1 <- suppressWarnings(as.numeric(getcol(pd_all, "monthspfs")))
pfs2 <- suppressWarnings(as.numeric(getcol(pd_all, "monthspfs.ar")))
diff_idx <- which(is.finite(pfs1) & is.finite(pfs2) & pfs1 != pfs2)
add_audit("PFS_fields", "n_different_samples", length(diff_idx),
          "monthspfs vs monthspfs.ar")
add_audit("PFS_fields", "different_values", paste(pfs1[diff_idx], pfs2[diff_idx], sep = "->", collapse = ";"))
# flow PC / pc_combest baseline vs post propagation
base_m <- pd_all[getcol(pd_all, "pointgroup") == "A_BeforeTreatment", ]
post_m <- pd_all[getcol(pd_all, "pointgroup") != "A_BeforeTreatment", ]
for (nm in c("pre_sort_flow_plasmacellpercent", "pc_combest")) {
  vb <- suppressWarnings(as.numeric(getcol(pd_all, nm)))
  okb <- getcol(pd_all, "pointgroup") == "A_BeforeTreatment" & is.finite(vb)
  bnames <- pd_all$geo_accession[okb]
  # compare post sample with baseline of same patient
  bid <- pd_all$`fnpatid:ch1`
  bid <- trimws(sub("fnpatid:", "", bid))
  base_val <- tapply(vb[okb], bid[okb], median, na.rm = TRUE)
  post_idx <- which(getcol(pd_all, "pointgroup") != "A_BeforeTreatment" & is.finite(vb))
  same <- sapply(post_idx, function(i) {
    p <- trimws(sub("fnpatid:", "", pd_all$`fnpatid:ch1`[i]))
    if (p %in% names(base_val) && is.finite(base_val[[p]])) vb[i] == base_val[[p]] else NA
  })
  add_audit("PC_propagation", paste0(nm, "_post_matches_baseline"),
            paste0(sum(same, na.rm = TRUE), "/", sum(!is.na(same))),
            "post PC value equals patient baseline value")
}
audit_df <- do.call(rbind, audit_rows)
write.table(audit_df, file.path(cur, "wbm_audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# extended sample metadata with baseline TTLL12 continuous
tt_base <- data.frame(patient_id = unique(cd138_patient),
                      baseline_TTLL12 = ttll12[match(unique(cd138_patient), cd138_patient)])
# one baseline CD138+ per patient; ensure unique
tt_base <- tt_base[!duplicated(tt_base$patient_id), ]
wbm_ext <- wbm_meta
wbm_ext$patient_id <- trimws(as.character(wbm_ext$patient_id))
wbm_ext$baseline_TTLL12 <- tt_base$baseline_TTLL12[match(wbm_ext$patient_id, tt_base$patient_id)]
wbm_ext$baseline_TTLL12_z <- as.numeric(scale(wbm_ext$baseline_TTLL12))
write.table(wbm_ext, file.path(cur, "wbm_extended_samples.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("Deep features built. WBM programs: ", ncol(wbm_scores_z),
        "; CD138+ programs: ", ncol(cd_mat_z),
        "; MCPcounter: ", ncol(mcp_scores),
        "; xCell: ", ncol(xcell_cell),
        "; EPIC: ", ncol(epic_scores),
        "; quanTIseq: ", ncol(q_scores),
        "; pseudo-subtraction pairs: ", nrow(pairs2))
