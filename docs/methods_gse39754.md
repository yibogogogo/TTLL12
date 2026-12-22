# Methods — GSE39754 differential analysis and volcano plot

## Dataset

GSE39754 (GEO), Affymetrix Human Gene 1.0 ST array (GPL5175), GEO2R-style
series matrix. The series contains 176 CD138-purified bone marrow plasma cell
samples: 6 healthy donors (CON) and 170 patients with newly diagnosed
multiple myeloma (MM). Group labels are taken from the GEO phenotype field
`!Sample_characteristics_ch1` (`diagnosis: Healthy Donor` /
`diagnosis: newly diagnosed multiple myeloma`), not from column order.

## Data retrieval and preprocessing

All steps are implemented in `scripts/01_prepare_gse39754.R`:

1. Pull the series matrix with
   `GEOquery::getGEO("GSE39754", GSEMatrix = TRUE, getGPL = FALSE)`
   (cached in `data/raw/geo/`; raw data are not committed).
2. Normalize the linear-scale probe matrix with
   `limma::normalizeBetweenArrays()` (quantile normalization).
3. Transform to `log2(normalized expression + 1)`.
4. Annotate probes with the GPL5175 annotation table (`GPL5175-3188.txt`,
   not committed): split `gene_assignment` on `//` and keep the first gene
   symbol; drop empty symbols and `---`.
5. For symbols with multiple probes, keep the probe with the highest median
   expression across all 176 samples.

Result: 17,804 gene symbols x 176 samples.

## Differential expression

`scripts/02_diff_limma_gse39754.R`:

- Design: `model.matrix(~ group)` with `group` as a factor with levels
  `CON`, `MM` (CON = reference); coefficient `groupMM`.
- `limma::lmFit()` -> `limma::eBayes()`.
- All 17,804 genes tested; Benjamini-Hochberg FDR (`adj.P.Val`).
- Significance: `adj.P.Val < 0.05`.
- Volcano classification additionally requires `|logFC| > 1`.

## Volcano plot

`scripts/03_volcano_gse39754.R`:

- x = limma log2 fold change (MM vs CON); y = `-log10(adj.P.Val)`.
- Dashed lines: `|logFC| = 1`, `adj.P.Val = 0.05`.
- Up (red), down (blue), not significant (grey); TTLL12 highlighted in gold
  and labeled.

Outputs: `results/figures/gse39754_volcano.pdf` and `.png` (300 dpi).

## Notes

- The original analysis filtered `topTable()` with `p.value = 0.05` (raw P)
  and, in a separate branch, `lfc = 2`; the current pipeline exports the full
  table and applies explicit `adj.P.Val` / `|logFC|` thresholds so that the
  thresholds are reproducible and visible.
- The healthy-donor group is small (n = 6) relative to MM (n = 170).
  Results are observational group comparisons.
- Raw expression data, the GPL5175 annotation table, and processed matrices
  are excluded from git; see `data/README.md`.
