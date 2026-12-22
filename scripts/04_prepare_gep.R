#!/usr/bin/env Rscript
# Prepare TTLL12 log2 expression from the GEP cohort for the boxplot.
#
# Inputs (not committed; large local files):
#   $TTLL12_GEP_HD_CSV  default: data/raw/gep/GEP.HD.MGUS.SMfullexpr.csv
#   $TTLL12_GEP_MM_CSV  default: data/raw/gep/MM除去MY组fullexpr.csv
#
# Processing (matches the original analysis):
#   - gene names containing " /// " are split into one row per symbol
#   - probes mapping to the same symbol are averaged across samples
#   - the two matrices (HD/MGUS/SMM and MM) are merged by symbol
#   - TTLL12 expression is log2(intensity + 1); no additional normalization
#     is applied (same as the original log2data_GEP object)
#
# Note: the MM matrix is the 414-sample MM set after removing the "MY" group
# (file name MM除去MY组fullexpr.csv); this matches the original plotting
# workbook data文件/GEP.HD.MGUS.SMM.MM.TTLL12.xlsx, whose second sheet records
# HD 22 / MGUS 44 / SMM 12 / MM (去除MY) 414.
#
# Output (data/curated/, committed; curated derived data, not raw public data):
#   - gep_ttll12_expression.tsv  columns: sample_id, group,
#     ttll12_intensity, ttll12_log2

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

in_dir <- Sys.getenv("TTLL12_GEP_DIR", file.path(root, "data", "raw", "gep"))
hd_csv <- Sys.getenv("TTLL12_GEP_HD_CSV",
                     file.path(in_dir, "GEP.HD.MGUS.SMfullexpr.csv"))
mm_csv <- Sys.getenv("TTLL12_GEP_MM_CSV",
                     file.path(in_dir, "MM除去MY组fullexpr.csv"))
out_dir <- file.path(root, "data", "curated")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

for (f in c(hd_csv, mm_csv)) {
  if (!file.exists(f)) stop("GEP input file not found: ", f,
                            "\nSet TTLL12_GEP_HD_CSV / TTLL12_GEP_MM_CSV or TTLL12_GEP_DIR.")
}

# Collapse " /// " multi-gene rows and average duplicate symbols (vectorized).
read_collapse_gep <- function(path) {
  dat <- read.csv(path, header = TRUE, check.names = FALSE)
  genes <- as.character(dat[[1]])
  mat <- as.matrix(dat[, -1, drop = FALSE])
  storage.mode(mat) <- "double"
  sp <- strsplit(genes, " /// ", fixed = TRUE)
  idx <- rep(seq_len(nrow(mat)), lengths(sp))
  g <- unlist(sp, use.names = FALSE)
  exp_mat <- mat[idx, , drop = FALSE]
  rs <- rowsum(exp_mat, g, na.rm = TRUE, reorder = TRUE)
  cnt <- rowsum((!is.na(exp_mat)) * 1, g, reorder = TRUE)
  rs / cnt
}

hd <- read_collapse_gep(hd_csv)
mm <- read_collapse_gep(mm_csv)
common <- intersect(rownames(hd), rownames(mm))
expr <- cbind(hd[common, , drop = FALSE], mm[common, , drop = FALSE])

if (!"TTLL12" %in% rownames(expr)) stop("TTLL12 not found in GEP matrix.")
vals <- log2(expr["TTLL12", ] + 1)

sample_id <- names(vals)
group <- ifelse(grepl("^HD[0-9]+$", sample_id), "HD",
         ifelse(grepl("^MGUS[0-9]+$", sample_id), "MGUS",
         ifelse(grepl("^SMM[0-9]+$", sample_id), "SMM",
         ifelse(grepl("^MM[0-9]+$", sample_id), "MM", NA_character_))))
if (anyNA(group)) stop("Unrecognized GEP sample names: ",
                       paste(head(sample_id[is.na(group)], 5), collapse = ", "))
tab <- table(group)
if (!identical(as.integer(tab[c("HD", "MGUS", "SMM", "MM")]), c(22L, 44L, 12L, 414L))) {
  stop("Unexpected GEP group sizes: ",
       paste(names(tab), tab, collapse = "; "))
}

out <- data.frame(
  sample_id = sample_id,
  group = group,
  ttll12_intensity = as.numeric(expr["TTLL12", ]),
  ttll12_log2 = as.numeric(vals),
  stringsAsFactors = FALSE
)

out_file <- file.path(out_dir, "gep_ttll12_expression.tsv")
write.table(out, out_file,
            sep = "\t", quote = FALSE, row.names = FALSE)

message("GEP matrix: ", nrow(expr), " symbols x ", ncol(expr), " samples")
message("Group sizes: ", paste(names(table(group)), table(group), collapse = "; "))
message("Wrote ", out_file)
