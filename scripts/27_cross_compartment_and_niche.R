#!/usr/bin/env Rscript
# Direction 1/4: CD138+ tumor programs <-> WBM microenvironment/niche programs
# in the 326 baseline paired patients; plus CCA, ridge, permutation null and
# adjustments for plasma-cell content/ISS/age/sex/site.
#
# Outputs (results/tables/):
#   deep_cross_compartment_corr.tsv
#   deep_cross_compartment_partial.tsv
#   deep_cross_compartment_perm.tsv
#   deep_cross_compartment_ttll12.tsv
#   deep_cross_compartment_niche.tsv
#   deep_cca.tsv
#   deep_ridge_summary.tsv
#   deep_ridge_coefficients.tsv
#   deep_ridge_top_predictors.tsv

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args) >= 1) args[1] else ".", mustWork = TRUE)
local_lib <- file.path(root, ".Rlib")
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))
suppressPackageStartupMessages(library(Hmisc))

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
wbm <- read_scores("wbm_program_scores_z.tsv")
mc <- read_scores("wbm_mcpcounter_z.tsv")
xc <- read_scores("wbm_xcell_z.tsv")
ep <- read_scores("wbm_epic_z.tsv")
qt <- read_scores("wbm_quantiseq_z.tsv")

# paired baseline table: 326 samples
paired <- base[base$sample_id %in% pairs$BM_geo_accession, ]
paired$PC_geo_accession <- pairs$PC_geo_accession[match(paired$sample_id, pairs$BM_geo_accession)]
paired$TTLL12_expr <- cd$TTLL12_expr[match(paired$PC_geo_accession, cd$sample_id)]
paired$TTLL12_z <- cd$TTLL12_z[match(paired$PC_geo_accession, cd$sample_id)]
paired$TTLL12_group <- factor(paired$TTLL12_group, levels = c("Low", "High"))
stopifnot(nrow(paired) == 326L, !anyNA(paired$TTLL12_expr))

cd_features <- c("TTLL12_z", setdiff(colnames(cd), c("sample_id", "patient_id",
                                                     "TTLL12_expr", "TTLL12_z",
                                                     "TTLL12_group")))
cd_mat <- data.matrix(cd[match(paired$PC_geo_accession, cd$sample_id),
                         cd_features, drop = FALSE])
rownames(cd_mat) <- paired$sample_id
wbm_features <- colnames(wbm)
wbm_mat <- wbm[paired$sample_id, , drop = FALSE]
mc_mat <- mc[paired$sample_id, , drop = FALSE]
xc_mat <- xc[paired$sample_id, , drop = FALSE]
ep_mat <- ep[paired$sample_id, , drop = FALSE]
qt_mat <- qt[paired$sample_id, , drop = FALSE]

# full Spearman correlation (pairwise complete)
rc <- rcorr(cbind(cd_mat, wbm_mat), type = "spearman")
r <- rc$r[cd_features, wbm_features, drop = FALSE]
p <- rc$P[cd_features, wbm_features, drop = FALSE]
corr <- as.data.frame(as.table(r), stringsAsFactors = FALSE)
names(corr) <- c("cd138_feature", "wbm_program", "rho")
corr$p <- as.vector(p)
corr$fdr <- p.adjust(corr$p, "BH")
corr <- corr[order(corr$p), ]
write.table(corr, file.path(out, "deep_cross_compartment_corr.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# partial correlation adjusting for PC score, ISS, age, sex, site
covars <- data.frame(pcscore = paired$pcscore, iss = factor(paired$iss),
                     age = paired$age, gender = factor(paired$gender),
                     site = factor(paired$site))
keep <- complete.cases(cd_mat) & complete.cases(wbm_mat) & complete.cases(covars)
X <- apply(cd_mat[keep, , drop = FALSE], 2, rank)
Y <- apply(wbm_mat[keep, , drop = FALSE], 2, rank)
C <- covars[keep, , drop = FALSE]
resid_col <- function(v) { fit <- lm(v ~ pcscore + iss + age + gender + site, data = C); residuals(fit) }
RX <- apply(X, 2, resid_col)
RY <- apply(Y, 2, resid_col)
n <- sum(keep); k <- 5
rpart <- cor(RX, RY)
dfree <- n - k - 2
tpart <- rpart * sqrt(dfree / (1 - rpart^2))
ppart <- 2 * pt(-abs(tpart), df = dfree)
part <- as.data.frame(as.table(rpart), stringsAsFactors = FALSE)
names(part) <- c("cd138_feature", "wbm_program", "partial_rho")
part$partial_p <- as.vector(ppart)
part$partial_fdr <- p.adjust(part$partial_p, "BH")
part$n <- n
part <- part[order(part$partial_p), ]
write.table(part, file.path(out, "deep_cross_compartment_partial.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# permutation null (1000 permutations of paired WBM rows; global)
set.seed(20261223)
cd_rank <- apply(cd_mat, 2, rank)
wbm_rank <- apply(wbm_mat, 2, rank)
cd_std <- scale(cd_rank); wbm_std <- scale(wbm_rank)
obs <- crossprod(cd_std, wbm_std) / (nrow(cd_std) - 1)
nperm <- 1000
count <- matrix(0, nrow = ncol(cd_std), ncol = ncol(wbm_std),
                dimnames = list(colnames(cd_std), colnames(wbm_std)))
for (i in seq_len(nperm)) {
  perm <- sample(nrow(wbm_std))
  rp <- crossprod(cd_std, wbm_std[perm, , drop = FALSE]) / (nrow(wbm_std) - 1)
  count <- count + (abs(rp) >= abs(obs) - 1e-12)
}
perm_p <- (count + 1) / (nperm + 1)
perm <- as.data.frame(as.table(perm_p), stringsAsFactors = FALSE)
names(perm) <- c("cd138_feature", "wbm_program", "empirical_p")
perm$n_perm <- nperm
perm$empirical_fdr <- p.adjust(perm$empirical_p, "BH")
perm <- perm[order(perm$empirical_p), ]
write.table(perm, file.path(out, "deep_cross_compartment_perm.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# focused tables
tt <- corr[corr$cd138_feature == "TTLL12_z", ]
tt <- tt[order(tt$p), ]
write.table(tt, file.path(out, "deep_cross_compartment_ttll12.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
niche <- corr[grepl("^NICHE_|^HEMATOPOIETIC|^GRANULOPOIESIS|^ERYTHROPOIESIS|^MEGAKARYOCYTE|^IRON_HEME", corr$wbm_program) |
              grepl("^NICHE_|^HEMATOPOIETIC|^GRANULOPOIESIS|^ERYTHROPOIESIS|^MEGAKARYOCYTE|^IRON_HEME", corr$cd138_feature), ]
write.table(niche, file.path(out, "deep_cross_compartment_niche.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# canonical correlation analysis
Zx <- scale(cd_mat); Zy <- scale(wbm_mat)
cc <- cancor(Zx, Zy)
kcca <- min(length(cc$cor), 10)
# permutation p for first canonical correlation
set.seed(20261223)
first_perm <- replicate(200, {
  cancor(Zx, Zy[sample(nrow(Zy)), , drop = FALSE])$cor[1]
})
cca <- data.frame(k = seq_len(kcca), canonical_correlation = cc$cor[1:kcca],
                  permutation_p_first = c((sum(abs(first_perm) >= abs(cc$cor[1])) + 1) / 201,
                                          rep(NA_real_, kcca - 1)))
write.table(cca, file.path(out, "deep_cca.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ridge regression of WBM programs on CD138+ programs (standardized; 5-fold CV lambda)
X <- scale(cd_mat); Y <- scale(wbm_mat)
lambdas <- 10^seq(-2, 3, length = 25)
set.seed(1)
folds <- sample(rep(1:5, length.out = nrow(X)))
cv_mse <- sapply(lambdas, function(lam) {
  mse <- c()
  for (f in 1:5) {
    tr <- folds != f; te <- !tr
    Xt <- X[tr, , drop = FALSE]; Yt <- Y[tr, , drop = FALSE]
    Xv <- X[te, , drop = FALSE]; Yv <- Y[te, , drop = FALSE]
    B <- solve(crossprod(Xt) + lam * diag(ncol(Xt)), crossprod(Xt, Yt))
    pred <- Xv %*% B
    mse <- c(mse, mean((Yv - pred)^2))
  }
  mean(mse)
})
lam_best <- lambdas[which.min(cv_mse)]
B <- solve(crossprod(X) + lam_best * diag(ncol(X)), crossprod(X, Y))
pred <- X %*% B
r2 <- sapply(seq_len(ncol(Y)), function(j) 1 - sum((Y[, j] - pred[, j])^2) / sum(Y[, j]^2))
ridge_summary <- data.frame(wbm_program = colnames(Y), lambda = lam_best,
                            cv_mse = min(cv_mse), in_sample_r2 = r2)
write.table(ridge_summary, file.path(out, "deep_ridge_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
coef_df <- as.data.frame(as.table(B), stringsAsFactors = FALSE)
names(coef_df) <- c("cd138_feature", "wbm_program", "coefficient")
write.table(coef_df, file.path(out, "deep_ridge_coefficients.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
top <- do.call(rbind, lapply(seq_len(ncol(B)), function(j) {
  z <- B[, j]; ord <- order(abs(z), decreasing = TRUE)[1:min(5, length(z))]
  data.frame(wbm_program = colnames(Y)[j], rank = seq_along(ord),
             cd138_feature = rownames(B)[ord], coefficient = z[ord])
}))
write.table(top, file.path(out, "deep_ridge_top_predictors.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("Cross-compartment analysis written. CD138 features: ", length(cd_features),
        "; WBM programs: ", length(wbm_features), "; paired n=", nrow(paired),
        "; partial n=", n, "; ridge lambda=", signif(lam_best, 3))
