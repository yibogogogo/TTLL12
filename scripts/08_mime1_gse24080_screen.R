#!/usr/bin/env Rscript
# Optional re-run of the Mime1 feature screening for GSE24080 (Dataset1).
#
# The original screen used Mime1::ML.Corefeature.Prog.Screen() on the
# 559-sample GSE24080 Dataset1 with the 65 DEG/AAG candidate genes
# (63 present in Dataset1), mode = "all", nodesize = 5, seed = 5201314.
# Results are already curated in data/curated/mime1_gse24080_feature_screen.tsv;
# running this script requires the Mime1 package (GitHub: l-magnificence/Mime)
# and all of its machine-learning dependencies.
#
# Usage:
#   Rscript scripts/08_mime1_gse24080_screen.R [repo_root]
#
# Output:
#   results/tables/mime1_gse24080_feature_screen_rerun.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

if (!requireNamespace("Mime1", quietly = TRUE)) {
  stop("Mime1 is not installed. Install it from https://github.com/l-magnificence/Mime first.")
}
suppressPackageStartupMessages(library(Mime1))

input <- read.delim(file.path(root, "data", "curated", "gse24080_dataset1_mime1_input.tsv"),
                    check.names = FALSE, stringsAsFactors = FALSE)
cand <- read.delim(file.path(root, "data", "curated", "mime1_gse24080_candidate_genes.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
candidate_genes <- cand$gene[cand$in_gse24080_dataset1]

res <- ML.Corefeature.Prog.Screen(
  InputMatrix = input,
  candidate_genes = candidate_genes,
  mode = "all",
  nodesize = 5,
  seed = 5201314
)

out <- data.frame(method = res$method, selected_gene = res$selected.fea,
                  stringsAsFactors = FALSE)
out_file <- file.path(root, "results", "tables", "mime1_gse24080_feature_screen_rerun.tsv")
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
write.table(out, out_file, sep = "\t", quote = FALSE, row.names = FALSE)

# Compare with the curated original result.
orig <- read.delim(file.path(root, "data", "curated", "mime1_gse24080_feature_screen.tsv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
pair_orig <- paste(orig$method, orig$selected_gene, sep = "||")
pair_new <- paste(out$method, out$selected_gene, sep = "||")
message("Same method/gene pairs as curated result: ", setequal(pair_orig, pair_new))
message("Wrote ", out_file)
