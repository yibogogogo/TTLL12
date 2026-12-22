#!/usr/bin/env Rscript
# Curate GSVA results for GSE136337 (TTLL12 High vs Low).
#
# Inputs: original GSVA workspace (not committed), containing the GSVA score
# matrix `gsva_es` and group table `df_group`:
#   TTLL12_GSVA_RDATA=/path/to/GSVA/.RData
# The grouping is the survival optimal-cutpoint classification from
# `scripts/11_prepare_survival_data.R` (GSE136337 OS: Low 267 / High 159).
#
# Outputs (curated, committed):
#   data/curated/gsva_ttll12_gse136337_selected_pathway_scores.tsv
#   data/curated/gsva_ttll12_gse136337_selected_pathway_stats.tsv
#   data/curated/gsva_ttll12_gse136337_limma_full.tsv.gz

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(limma)
})

curated_dir <- file.path(root, "data", "curated")
dir.create(curated_dir, recursive = TRUE, showWarnings = FALSE)

gsva_rdata <- Sys.getenv("TTLL12_GSVA_RDATA",
                         file.path(root, "data", "raw", "gsva", "GSVA.RData"))
if (!file.exists(gsva_rdata)) stop("GSVA workspace not found: ", gsva_rdata)

e <- new.env()
load(gsva_rdata, envir = e)
if (!all(c("gsva_es", "df_group") %in% ls(e))) {
  stop("gsva_es and df_group are required in ", gsva_rdata)
}
gsva_es <- e$gsva_es
df_group <- e$df_group
stopifnot(identical(colnames(gsva_es), rownames(df_group)))

# Group check against the curated survival table (same GSE136337 OS groups).
surv_file <- file.path(curated_dir, "survival_ttll12_gse136337_os.tsv")
if (file.exists(surv_file)) {
  sv <- read.delim(surv_file, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(identical(sv$sample_id, rownames(df_group)),
            identical(as.character(sv$group), as.character(df_group$TTLL12_group)))
}

# Recompute the full limma table (Low reference, High vs Low) from gsva_es.
group <- factor(df_group$TTLL12_group, levels = c("Low", "High"))
design <- model.matrix(~ group)
colnames(design) <- sub("^group", "group_list", colnames(design))
fit <- lmFit(gsva_es, design)
efit <- eBayes(fit)
tt <- topTable(efit, adjust = "BH", coef = "group_listHigh",
               number = Inf, sort.by = "P")
tt$pathway <- rownames(tt)
tt <- tt[, c("pathway", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B")]

# Check against the original saved topTable (filtered P < 0.0005).
if ("allDiff_pair" %in% ls(e)) {
  old <- e$allDiff_pair
  stopifnot(all(rownames(old) %in% tt$pathway))
  m <- match(rownames(old), tt$pathway)
  cat("max |logFC diff| vs saved topTable:", max(abs(old$logFC - tt$logFC[m])), "\n")
  cat("max |adj.P diff| vs saved topTable:", max(abs(old$adj.P.Val - tt$adj.P.Val[m])), "\n")
}

con <- gzfile(file.path(curated_dir, "gsva_ttll12_gse136337_limma_full.tsv.gz"), "wt")
write.table(tt, con, sep = "\t", quote = FALSE, row.names = FALSE)
close(con)

# Selected pathways and display metadata (order follows the reference figure).
meta <- data.frame(
  pathway = c(
    "GOCC_RNA_POLYMERASE_I_COMPLEX",
    "GOCC_90S_PRERIBOSOME",
    "GOBP_RRNA_TRANSCRIPTION",
    "GOBP_RIBOSOMAL_SMALL_SUBUNIT_BIOGENESIS",
    "GOBP_DE_NOVO_IMP_BIOSYNTHETIC_PROCESS",
    "GOBP_DE_NOVO_AMP_BIOSYNTHETIC_PROCESS",
    "GOCC_CHAPERONIN_CONTAINING_T_COMPLEX",
    "GOBP_PROTEIN_FOLDING_IN_ENDOPLASMIC_RETICULUM",
    "GOBP_CELLULAR_RESPONSE_TO_UNFOLDED_PROTEIN",
    "GOBP_RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS",
    "GOBP_ERAD_PATHWAY",
    "GOBP_IRE1_MEDIATED_UNFOLDED_PROTEIN_RESPONSE",
    "GOBP_AUTOPHAGOSOME_ORGANIZATION",
    "GOBP_AUTOPHAGOSOME_MATURATION",
    "GOBP_POSITIVE_REGULATION_OF_TELOMERASE_RNA_LOCALIZATION_TO_CAJAL_BODY",
    "GOBP_SCARNA_LOCALIZATION_TO_CAJAL_BODY",
    "GOBP_POSITIVE_REGULATION_OF_PROTEIN_LOCALIZATION_TO_CAJAL_BODY"
  ),
  label = c(
    "RNA Pol I Complex", "90S Preribosome",
    "rRNA Transcription", "40S Biogenesis",
    "De Novo IMP Synthesis", "De Novo AMP Synthesis",
    "CCT / TriC Chaperonin", "ER Protein Folding",
    "Unfolded Protein Response", "ER Stress Response",
    "ERAD Pathway", "IRE1-Mediated UPR",
    "Autophagosome Organization", "Autophagosome Maturation",
    "Telomerase RNA Localization", "scaRNA Localization",
    "Protein Localization"
  ),
  category = c(
    rep("合成端 · 核糖体生成", 4),
    rep("合成端 · 核苷酸从头合成", 2),
    rep("折叠端 · 折叠 / 伴侣", 2),
    rep("质控端 · UPR-ERAD", 4),
    rep("质控端 · 自噬", 2),
    rep("加工端 · Cajal 体 RNP 定位", 3)
  ),
  stringsAsFactors = FALSE
)
if (!all(meta$pathway %in% rownames(gsva_es))) {
  stop("Missing selected pathways: ",
       paste(meta$pathway[!meta$pathway %in% rownames(gsva_es)], collapse = ", "))
}

grp <- factor(df_group$TTLL12_group, levels = c("Low", "High"))
sc <- gsva_es[meta$pathway, rownames(df_group), drop = FALSE]

stats <- do.call(rbind, lapply(meta$pathway, function(p) {
  v <- as.numeric(sc[p, ])
  lo <- v[grp == "Low"]; hi <- v[grp == "High"]
  nl <- length(lo); nh <- length(hi)
  sel <- sd(lo) / sqrt(nl); seh <- sd(hi) / sqrt(nh)
  sed <- sqrt(sel^2 + seh^2)
  d <- mean(hi) - mean(lo)
  i <- match(p, tt$pathway)
  adjp <- tt$adj.P.Val[i]
  sig <- if (adjp < 0.001) "***" else if (adjp < 0.01) "**" else
    if (adjp < 0.05) "*" else "ns"
  data.frame(
    pathway = p, label = meta$label[match(p, meta$pathway)],
    category = meta$category[match(p, meta$pathway)],
    n_low = nl, n_high = nh,
    mean_low = mean(lo), mean_high = mean(hi),
    se_low = sel, se_high = seh,
    diff_high_minus_low = d,
    se_diff = sed,
    ci95_low = d - 1.96 * sed,
    ci95_high = d + 1.96 * sed,
    limma_logFC = tt$logFC[i],
    limma_P = tt$P.Value[i],
    limma_adjP = adjp,
    significance = sig,
    stringsAsFactors = FALSE
  )
}))
stopifnot(all(abs(stats$limma_logFC - stats$diff_high_minus_low) < 1e-8))

write.table(stats,
            file.path(curated_dir, "gsva_ttll12_gse136337_selected_pathway_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Score matrix for the selected pathways.
scores <- data.frame(
  sample_id = rownames(df_group),
  group = as.character(df_group$TTLL12_group),
  as.data.frame(t(sc), check.names = FALSE),
  check.names = FALSE, stringsAsFactors = FALSE
)
write.table(scores,
            file.path(curated_dir, "gsva_ttll12_gse136337_selected_pathway_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("GSVA terms total: ", nrow(gsva_es), "; selected: ", nrow(stats))
message("All selected pathways significant (***): ", all(stats$significance == "***"))
message("Wrote curated GSVA scores, selected-pathway stats, and full limma table.")
