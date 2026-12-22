#!/usr/bin/env Rscript
# Prepare GSE39754 (MM vs healthy donor) expression matrix for limma analysis.
#
# Usage:
#   Rscript scripts/01_prepare_gse39754.R [repo_root]
#
# Inputs:
#   - GSE39754 series matrix is pulled with GEOquery::getGEO() into
#     data/raw/geo/ (not committed).
#   - GPL5175 annotation table (GPL5175-3188.txt, not committed) is read from
#     $TTLL12_GPL_FILE (default: data/raw/GPL5175-3188.txt).
#
# Outputs (data/processed/, not committed):
#   - gse39754_symbol_log2.rds   gene symbol x sample matrix (log2(x + 1))
#   - gse39754_sample_metadata.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(stringr)
})

geo_cache <- Sys.getenv("TTLL12_GEO_CACHE", file.path(root, "data", "raw", "geo"))
gpl_file  <- Sys.getenv("TTLL12_GPL_FILE", file.path(root, "data", "raw", "GPL5175-3188.txt"))
out_dir   <- file.path(root, "data", "processed")
dir.create(geo_cache, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Large GEO downloads can exceed the default 120 s timeout.
options(timeout = 600)

if (!file.exists(gpl_file)) {
  stop("GPL5175 annotation file not found: ", gpl_file,
       "\nSet TTLL12_GPL_FILE to the GPL5175-3188.txt path.")
}

# ---- 1. Pull GSE39754 series matrix (GEOquery downloads if not cached) ----
gse <- getGEO("GSE39754", GSEMatrix = TRUE, getGPL = FALSE, destdir = geo_cache)
if (length(gse) != 1) stop("Expected one GSE39754 expression set, got ", length(gse))
eset <- gse[[1]]

exprSet <- exprs(eset)
pdata <- pData(eset)
stopifnot(identical(colnames(exprSet), rownames(pdata)))

# Group labels are derived from the GEO phenotype field rather than sample order.
diag_cols <- names(pdata)[vapply(pdata, function(x) any(grepl("^diagnosis:", x)), logical(1))]
if (length(diag_cols) == 0) stop("No 'diagnosis:' field found in GSE39754 pData.")
diagnosis <- trimws(sub("^diagnosis:\\s*", "", pdata[[diag_cols[1]]]))
group <- ifelse(grepl("^Healthy", diagnosis, ignore.case = TRUE), "CON",
         ifelse(grepl("myeloma", diagnosis, ignore.case = TRUE), "MM", NA_character_))
if (anyNA(group)) stop("Unrecognized diagnosis values: ",
                       paste(unique(diagnosis[is.na(group)]), collapse = "; "))
if (sum(group == "CON") != 6L || sum(group == "MM") != 170L) {
  stop("Unexpected group sizes: ", paste(names(table(group)), table(group), collapse = " "))
}

# ---- 2. Normalization and log2 transform (same order as original analysis) ----
expr_norm <- normalizeBetweenArrays(exprSet)
dat <- log2(expr_norm + 1)

meta <- data.frame(
  sample_id = colnames(exprSet),
  geo_accession = pdata$geo_accession,
  title = pdata$title,
  diagnosis = diagnosis,
  group = group,
  stringsAsFactors = FALSE
)

# ---- 3. Probe-to-symbol annotation (GPL5175 gene_assignment, first symbol) ----
b <- read.table(gpl_file, header = TRUE, quote = "\"", sep = "\t",
                check.names = FALSE, fill = NA)
b$symbol <- trimws(str_split(b$gene_assignment, "//", simplify = TRUE)[, 2])
ids <- data.frame(probe_id = b$ID, symbol = b$symbol, stringsAsFactors = FALSE)
ids <- ids[ids$symbol != "" & !is.na(ids$symbol) & !str_detect(ids$symbol, "---"), ]

dat <- dat[rownames(dat) %in% ids$probe_id, ]
ids <- ids[match(rownames(dat), ids$probe_id), ]
ids$median <- apply(dat, 1, median)
ids <- ids[order(ids$symbol, ids$median, decreasing = TRUE), ]
ids <- ids[!duplicated(ids$symbol), ]
dat <- dat[rownames(dat) %in% ids$probe_id, ]
rownames(dat) <- ids$symbol

if (!"TTLL12" %in% rownames(dat)) stop("TTLL12 not found after annotation.")
message("Prepared matrix: ", nrow(dat), " genes x ", ncol(dat), " samples")
message("Group sizes: ", paste(names(table(meta$group)), table(meta$group), collapse = "; "))

saveRDS(dat, file.path(out_dir, "gse39754_symbol_log2.rds"), compress = "gzip")
write.table(meta, file.path(out_dir, "gse39754_sample_metadata.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("Wrote ", file.path(out_dir, "gse39754_symbol_log2.rds"))
message("Wrote ", file.path(out_dir, "gse39754_sample_metadata.tsv"))
