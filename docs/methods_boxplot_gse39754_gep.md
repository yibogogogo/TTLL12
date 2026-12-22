# Methods — TTLL12 boxplot (GSE39754 and GEP)

## Data

- **GSE39754**: TTLL12 expression from the processed matrix produced by
  `scripts/01_prepare_gse39754.R` (limma quantile normalization on the
  linear-scale matrix, then `log2(x + 1)`). The boxplot uses CON (healthy
  donor, n = 6) and MM (n = 170).
- **GEP**: TTLL12 expression from the GEP cohort matrices
  `GEP.HD.MGUS.SMfullexpr.csv` and `MM除去MY组fullexpr.csv`
  (`scripts/04_prepare_gep.R`):
  1. rows with multiple symbols (` /// `) are split one symbol per row;
  2. probes mapping to the same symbol are averaged across samples;
  3. the two matrices are merged by symbol (21,205 symbols x 492 samples);
  4. TTLL12 is `log2(intensity + 1)`, with no additional between-array
     normalization, matching the original `log2data_GEP_TTLL12only_ready2compare.Rdata`.
  The boxplot uses HD (n = 22) and MM (n = 414); MGUS and SMM are not shown.

The reconstructed GEP TTLL12 vector matches the original saved vector to
`< 6e-8` on all 492 samples.

## Statistics

- Test: Welch two-sample t-test (R `t.test()`, default) on log2 expression
  for each panel separately:
  - GSE39754: MM vs CON, t = -4.92, df = 5.04, p = 4.31e-3
  - GEP: MM vs HD, t = -3.51, df = 23.98, p = 1.79e-3
- Significance stars use the cutpoints of the original analysis:
  `****` p < 1e-4, `***` p < 1e-3, `**` p < 1e-2, `*` p < 0.05, `ns` otherwise.
  One comparison is displayed per panel, so no multi-comparison adjustment
  is applied.
- Note: these boxplot p-values are Welch t-tests and differ from the limma
  moderated p-value in the volcano analysis (TTLL12 adj.P = 3.99e-25 for
  GSE39754).

## Plot

`scripts/05_boxplot_ttll12_gse39754_gep.R` draws boxplots (median line,
IQR box, 1.5 x IQR whiskers, outliers hidden) with jittered grey points
showing all samples, sample-size labels, and the significance bracket.
Blue = control (CON / HD), red = MM. Outputs:
`results/figures/ttll12_boxplot_gse39754_gep.pdf` and `.png` (300 dpi);
statistics in `results/tables/ttll12_boxplot_stats.tsv`.
