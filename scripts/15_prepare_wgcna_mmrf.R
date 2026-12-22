#!/usr/bin/env Rscript
# Prepare curated WGCNA results for MMRF-COMPASS (859 expression samples).
#
# Inputs (local raw files, not committed; set TTLL12_WGCNA_DIR):
#   WGCNA_ready_data.RData  (objects datExpr [859 x 16511], cli [859 x 3])
#   MMRF_bluegenes.Rdata    (blue_module_genes, 725 genes)
#   ppi_network_advanced_nodes.txt / ppi_network_advanced_edges.txt
# The final module network and TOM plot inputs are curated intermediate files:
#   data/curated/wgcna_mmrf_network.rds
#   data/curated/wgcna_mmrf_tomplot_inputs.rds
# If they are absent, the network is rebuilt with the original parameters
# (power=4, TOMType="unsigned", minModuleSize=30, mergeCutHeight=0.2,
#  deepSplit=3, numericLabels=TRUE, pamRespectsDendro=FALSE) and the TOM
# inputs are recomputed (set.seed(10), 700 selected genes, power=4).
#
# Outputs (curated, committed):
#   wgcna_mmrf_module_colors.tsv
#   wgcna_mmrf_module_eigengenes.tsv
#   wgcna_mmrf_traits.tsv
#   wgcna_mmrf_module_trait_stats.tsv
#   wgcna_mmrf_blue_gene_stats.tsv
#   wgcna_mmrf_go_enrichment_full.tsv
#   wgcna_mmrf_go_enrichment_selected.tsv
#   ppi_ttll12_nodes.tsv / ppi_ttll12_edges.tsv
#
# IMPORTANT legacy note: in the original workspace the row order of `cli`
# differs from `datExpr`. The original code computed gene significance and
# module-trait correlations by position, not by sample ID. Legacy columns
# below reproduce that behaviour; aligned columns join by sample_id and are
# provided for the corrected analysis.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(WGCNA)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(DBI)
})

raw_dir <- Sys.getenv("TTLL12_WGCNA_DIR", file.path(root, "data", "raw", "wgcna"))
curated_dir <- file.path(root, "data", "curated")
dir.create(curated_dir, recursive = TRUE, showWarnings = FALSE)

e <- new.env()
load(file.path(raw_dir, "WGCNA_ready_data.RData"), envir = e)
datExpr <- e$datExpr
cli <- e$cli
e2 <- new.env()
load(file.path(raw_dir, "MMRF_bluegenes.Rdata"), envir = e2)
blue_module_genes <- e2$blue_module_genes

# ---- network (use curated intermediate; rebuild only if missing) ----
net_file <- file.path(curated_dir, "wgcna_mmrf_network.rds")
if (file.exists(net_file)) {
  net <- readRDS(net_file)
} else {
  message("Rebuilding MMRF WGCNA network with original parameters ...")
  net <- blockwiseModules(
    datExpr, power = 4, TOMType = "unsigned",
    minModuleSize = 30, mergeCutHeight = 0.2, deepSplit = 3,
    numericLabels = TRUE, pamRespectsDendro = FALSE,
    saveTOMs = FALSE, verbose = 3
  )
  saveRDS(net, net_file)
}

moduleColors <- labels2colors(net$colors)
names(moduleColors) <- names(net$colors)
stopifnot(identical(sort(names(moduleColors)[moduleColors == "blue"]),
                    sort(blue_module_genes)))

write.table(
  data.frame(gene = names(moduleColors),
             module_label = as.integer(net$colors[names(moduleColors)]),
             module_color = unname(moduleColors)),
  file.path(curated_dir, "wgcna_mmrf_module_colors.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ---- module eigengenes (sample order = datExpr row order) ----
MEs0 <- moduleEigengenes(datExpr, moduleColors)$eigengenes
MEs <- orderMEs(MEs0)
me_out <- data.frame(sample_id = rownames(MEs), MEs, check.names = FALSE)
write.table(me_out, file.path(curated_dir, "wgcna_mmrf_module_eigengenes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- traits (keep original cli row order for legacy positional pairing) ----
traits <- data.frame(
  sample_id = rownames(cli),
  iss_stage_numeric = cli$iss_stage_numeric,
  OS.time = cli$OS.time,
  stringsAsFactors = FALSE
)
traits$iss_stage_numeric_filled <- traits$iss_stage_numeric
traits$iss_stage_numeric_filled[is.na(traits$iss_stage_numeric_filled)] <-
  median(traits$iss_stage_numeric_filled, na.rm = TRUE)
write.table(traits, file.path(curated_dir, "wgcna_mmrf_traits.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Legacy order: traits are used in their original row order (positional pairing
# with MEs/datExpr rows). Aligned order: match by sample_id.
trait_legacy <- as.matrix(traits[, c("iss_stage_numeric_filled", "OS.time")])
traits_aligned <- traits[match(rownames(MEs), traits$sample_id), ]
trait_aligned <- as.matrix(traits_aligned[, c("iss_stage_numeric_filled", "OS.time")])

moduleTraitCor_legacy <- cor(MEs, trait_legacy, use = "p", method = "spearman")
moduleTraitP_legacy <- corPvalueStudent(moduleTraitCor_legacy, nrow(MEs))
moduleTraitCor_aligned <- cor(MEs, trait_aligned, use = "p", method = "spearman")
moduleTraitP_aligned <- corPvalueStudent(moduleTraitCor_aligned, nrow(MEs))

mt <- data.frame(
  module = rownames(moduleTraitCor_legacy),
  iss_cor_legacy = moduleTraitCor_legacy[, 1],
  iss_p_legacy = moduleTraitP_legacy[, 1],
  os_cor_legacy = moduleTraitCor_legacy[, 2],
  os_p_legacy = moduleTraitP_legacy[, 2],
  iss_cor_aligned = moduleTraitCor_aligned[, 1],
  iss_p_aligned = moduleTraitP_aligned[, 1],
  os_cor_aligned = moduleTraitCor_aligned[, 2],
  os_p_aligned = moduleTraitP_aligned[, 2],
  stringsAsFactors = FALSE
)
write.table(mt, file.path(curated_dir, "wgcna_mmrf_module_trait_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- blue-module gene MM and GS (legacy vs aligned) ----
modNames <- substring(names(MEs), 3)
gMM <- as.data.frame(cor(datExpr, MEs, use = "p"))
names(gMM) <- modNames

# legacy: fill ISS NA with median, then pair by position (cli order != datExpr order)
OS_legacy <- traits$OS.time
ISS_legacy <- traits$iss_stage_numeric_filled
GS_legacy_iss <- as.numeric(cor(datExpr, ISS_legacy, use = "p"))
GS_legacy_os <- as.numeric(cor(datExpr, OS_legacy, use = "p"))
names(GS_legacy_iss) <- colnames(datExpr)
names(GS_legacy_os) <- colnames(datExpr)

# aligned: match traits to datExpr samples by sample_id
traits_dat <- traits[match(rownames(datExpr), traits$sample_id), ]
GS_aligned_iss <- as.numeric(cor(datExpr, traits_dat$iss_stage_numeric_filled, use = "p"))
GS_aligned_os <- as.numeric(cor(datExpr, traits_dat$OS.time, use = "p"))
names(GS_aligned_iss) <- colnames(datExpr)
names(GS_aligned_os) <- colnames(datExpr)

blue_stats <- data.frame(
  gene = blue_module_genes,
  mm_blue = as.numeric(gMM[blue_module_genes, "blue"]),
  gs_iss_legacy = GS_legacy_iss[blue_module_genes],
  gs_os_legacy = GS_legacy_os[blue_module_genes],
  gs_iss_aligned = GS_aligned_iss[blue_module_genes],
  gs_os_aligned = GS_aligned_os[blue_module_genes],
  stringsAsFactors = FALSE
)
write.table(blue_stats, file.path(curated_dir, "wgcna_mmrf_blue_gene_stats.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- GO enrichment of blue module genes ----
con <- dbconn(org.Hs.eg.db)
dbExecute(con, "PRAGMA temp_store=MEMORY")
ego <- enrichGO(
  gene = blue_module_genes, keyType = "SYMBOL", OrgDb = org.Hs.eg.db,
  ont = "ALL", pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
  readable = FALSE
)
go_df <- as.data.frame(ego)
go_df$GeneRatio_num <- vapply(strsplit(go_df$GeneRatio, "/"),
                              function(z) as.numeric(z[1]) / as.numeric(z[2]),
                              numeric(1))
write.table(go_df, file.path(curated_dir, "wgcna_mmrf_go_enrichment_full.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

targets <- c(
  "ribonucleoprotein complex biogenesis", "ribosome biogenesis",
  "rRNA metabolic process", "rRNA processing",
  "RNA localization to Cajal body",
  "preribosome", "mitochondrial protein-containing complex",
  "mitochondrial intermembrane space", "organelle envelope lumen",
  "chaperonin-containing T-complex",
  "catalytic activity, acting on RNA", "ligase activity",
  "unfolded protein binding", "catalytic activity, acting on a tRNA",
  "DNA-directed 5'-3' RNA polymerase activity"
)
idx <- match(targets, go_df$Description)
if (anyNA(idx)) {
  stop("Missing GO terms: ", paste(targets[is.na(idx)], collapse = "; "))
}
go_sel <- go_df[idx, ]
go_sel$display_order <- seq_len(nrow(go_sel))
write.table(go_sel, file.path(curated_dir, "wgcna_mmrf_go_enrichment_selected.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- PPI network of TTLL12 (nodes/edges curated) ----
nodes <- read.delim(file.path(raw_dir, "ppi_network_advanced_nodes.txt"),
                    check.names = FALSE, stringsAsFactors = FALSE)
edges <- read.delim(file.path(raw_dir, "ppi_network_advanced_edges.txt"),
                    check.names = FALSE, stringsAsFactors = FALSE)
write.table(nodes, file.path(curated_dir, "ppi_ttll12_nodes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(edges, file.path(curated_dir, "ppi_ttll12_edges.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- TOM plot inputs (curated intermediate; compute only if missing) ----
tom_file <- file.path(curated_dir, "wgcna_mmrf_tomplot_inputs.rds")
if (!file.exists(tom_file)) {
  nSelect <- 700
  set.seed(10)
  select <- sample(ncol(datExpr), size = nSelect)
  dissTOM <- 1 - TOMsimilarityFromExpr(datExpr, power = 4)
  selectTOM <- dissTOM[select, select]
  selectTree <- hclust(as.dist(selectTOM), method = "average")
  plotDiss <- selectTOM^7
  diag(plotDiss) <- NA
  saveRDS(list(plotDiss = plotDiss, selectTree = selectTree,
               selectColors = moduleColors[select],
               selectGenes = colnames(datExpr)[select],
               nGenes = ncol(datExpr), nSelect = nSelect,
               power = 4, seed = 10), tom_file)
}

cat("WGCNA curated data written. modules:", length(unique(moduleColors)),
    " blue genes:", length(blue_module_genes), "\n")
cat("Legacy trait alignment mismatch: setequal=",
    setequal(rownames(datExpr), traits$sample_id),
    " identical=", identical(rownames(datExpr), traits$sample_id), "\n")
