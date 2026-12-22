# TTLL12 — GSE39754 differential expression

Re-analysis of TTLL12 expression in multiple myeloma (MM) versus healthy
donor plasma cells from GEO dataset **GSE39754**. Current repository scope:
differential expression (limma) and the volcano plot. Additional figures and
analyses will be added later.

## Key result

TTLL12 is higher in newly diagnosed MM than in healthy donor plasma cells
(limma, MM vs healthy donor):

- log2 fold change = **2.113** (≈ 4.3-fold)
- moderated t = 13.03
- BH-adjusted P = **3.99e-25**

Dataset: 176 CD138-purified bone marrow plasma cells from GSE39754
(6 healthy donors, 170 newly diagnosed MM; GPL5175).

Across all 17,804 tested genes: 11,902 have adj.P.Val < 0.05;
3,067 have adj.P.Val < 0.05 and |logFC| > 1 (2,034 up, 1,033 down).

## Pipeline

Everything was re-implemented as a small, reproducible R pipeline:

1. **`scripts/01_prepare_gse39754.R`**
   - Pulls GSE39754 with `GEOquery::getGEO()` (cached, raw data not committed).
   - Derives CON/MM labels from the GEO `diagnosis:` phenotype field.
   - `limma::normalizeBetweenArrays()` followed by `log2(x + 1)`.
   - Maps probes to gene symbols using the GPL5175 annotation table
     (first symbol in `gene_assignment`), then keeps the probe with the
     highest median expression per symbol (17,804 symbols × 176 samples).
2. **`scripts/02_diff_limma_gse39754.R`**
   - `limma` design `~ group` (CON reference), `eBayes()`, BH FDR.
   - Exports full table, adj.P.Val < 0.05, and adj.P.Val < 0.05 & |logFC| > 1.
3. **`scripts/03_volcano_gse39754.R`**
   - Volcano plot with thresholds |logFC| > 1 and adj.P.Val < 0.05.
   - TTLL12 highlighted and labeled.

The processed matrix (17,804 × 176) and the 11,902-gene limma result match
the original local analysis to floating-point precision
(max |Δ logFC| < 1e-13), confirming the reconstruction is faithful.

See `docs/methods_gse39754.md` for details and `data/README.md` for inputs.

## Repository layout

```
scripts/    R pipeline (01 prepare -> 02 limma -> 03 volcano)
docs/       methods notes
data/       raw/processed placeholders (data are git-ignored)
results/
  tables/   limma result tables (.tsv.gz)
  figures/  gse39754_volcano.pdf / .png
env/        input checksums, session info
```

## Requirements

R (>= 4.2) with:

- `GEOquery` (Bioconductor)
- `limma` (Bioconductor)
- `stringr`
- `ggplot2`, `ggrepel`, `dplyr`

Example installation:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("GEOquery", "limma"))
install.packages(c("stringr", "ggplot2", "ggrepel", "dplyr"))
```

## How to run

From the repository root:

```bash
export TTLL12_GPL_FILE=/path/to/GPL5175-3188.txt   # not committed (large)
bash scripts/run_gse39754.sh
```

or run the three scripts individually:

```bash
Rscript scripts/01_prepare_gse39754.R .
Rscript scripts/02_diff_limma_gse39754.R .
Rscript scripts/03_volcano_gse39754.R .
```

`scripts/01_prepare_gse39754.R` downloads the GSE39754 series matrix through
`GEOquery` into `data/raw/geo/` if it is not already cached; set
`TTLL12_GEO_CACHE` to reuse an existing cache directory.

## Outputs

| File | Description |
|---|---|
| `results/tables/gse39754_limma_full.tsv.gz` | 17,804 genes, full limma statistics |
| `results/tables/gse39754_limma_adjp005.tsv.gz` | 11,902 genes, adj.P.Val < 0.05 |
| `results/tables/gse39754_limma_adjp005_lfc1.tsv.gz` | 3,067 genes, adj.P.Val < 0.05 & \|logFC\| > 1 |
| `results/tables/gse39754_ttll12_stats.tsv` | TTLL12 row |
| `results/figures/gse39754_volcano.pdf` | vector figure |
| `results/figures/gse39754_volcano.png` | 300 dpi raster figure |

## Notes and limitations

- Raw expression data and the GPL5175 annotation table are not committed.
  The pipeline pulls GSE39754 via `GEOquery`; supply the GPL5175 text
  annotation via `TTLL12_GPL_FILE` (see `data/README.md`).
- The healthy-donor group is small (n = 6) compared with MM (n = 170);
  results are observational group comparisons, not causal claims.
- Significance uses BH-adjusted P < 0.05; the volcano plot additionally uses
  |logFC| > 1.
