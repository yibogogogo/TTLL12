# Methods — paired baseline immune-infiltration analysis (GSE136337 / GSE136324)

## Dataset audit and pairing

- **GSE136337** is **CD138+-selected plasma cells** (426 newly diagnosed MM
  patients, all baseline). The series matrix `source_name_ch1` is
  `CD138+-selected plasma cell RNA from patients` (not whole bone marrow).
- **GSE136324** is the paired **whole bone marrow (WBM)** cohort from the
  same study (series title `..._1` vs GSE136337 `..._2`): 867 WBM samples
  from 436 patients, with 8 sampling point groups
  (`pointgroup: A_BeforeTreatment` 354, plus post-treatment / transplant /
  maintenance time points).
- Matching GSE136337 and GSE136324 by patient ID (`fnpatid`) gives 794 WBM
  samples from 401 patients. This is what the original `immune.R` used.
  However, **only 326 of those 794 samples are baseline**
  (`A_BeforeTreatment`, beforetreatment = 1); the other 468 are
  post-baseline samples from 1-5 time points per patient.
- Restricting to baseline and requiring a 1:1 pair gives **326 patients**:
  - 326 unique patients, 326 unique WBM samples, 326 unique CD138+ samples;
  - WBM and CD138+ sampling dates are identical for all 326 pairs;
  - Low 204 / High 122;
  - all baseline samples have `narrow_include = 1` and `wide_pointoutlier = 0`.
- **Conclusion**: the cohort/pairing (GSE136337 CD138+ ↔ GSE136324 WBM) is
  the right pairing, but the original code used all 794 WBM samples
  (including 468 post-treatment samples) and ignored repeated measures.
  The corrected analysis uses the 326 baseline 1:1 pairs. Note that
  `cluster` in the GSE136324 metadata (CD-1, CD-2, HY, LB, MF, MS, PR) is the
  **TC molecular subtype**, not an immune-microenvironment cluster, and was
  not used as an immune readout.

## Methods

- **CIBERSORT**: existing LM22 deconvolution result matrix (`result`,
  794 samples × 22 cell types) was subset to the 326 baseline WBM samples.
  Wilcoxon rank-sum test per cell type, BH FDR across 22 cell types.
  QC from the result matrix: median correlation 0.337 (IQR ~0.30–0.40),
  median RMSE 0.95, which indicates a relatively poor deconvolution fit in
  WBM; the CIBERSORT result was originally computed with all 794 samples
  after `limma::normalizeBetweenArrays` + `2^x`, and deconvolution is
  per-sample, so subsetting is used here; a baseline-only re-run of
  CIBERSORT could slightly change estimates.
- **ssGSEA (29 signatures)**: existing 29-signature score matrix
  (`ssGSEA_matrix`, 29 × 794, from the 16+13 signature workbook) was subset
  to the 326 baseline samples. Differential score: `limma` design
  `~ TTLL12_group`, BH FDR.
- **28-cell-type marker score (exploratory sensitivity)**: because the old
  workspace did not retain the 28-cell-type ssGSEA score matrix (only a
  `Data_summary` table from an earlier mixed run), marker genes from
  `genesets` (CellReports/mmc3 28 cell types) were scored as the mean
  z-score across baseline WBM samples; Wilcoxon + BH. This is **not** a
  re-run of GSVA ssGSEA and is labelled exploratory.
- All analyses use the existing TTLL12 High/Low grouping from GSE136337
  (High 122 / Low 204 in the baseline paired subset); group labels were
  not re-defined.

## Results

No comparison reached BH-FDR < 0.05 on the correctly paired baseline WBM
(n = 326):

- CIBERSORT LM22: minimum FDR 0.664; top nominal Neutrophils
  (p = 0.046, lower in High; mean 0.076 → 0.066). No other cell type
  reached nominal p < 0.05.
- 29 ssGSEA signatures: minimum FDR 0.631; top nominal Macrophages
  (p = 0.034, logFC = -0.013), Neutrophils (p = 0.047, logFC = -0.012),
  TIL (p = 0.065); all tend to be lower in High.
- 28-cell marker score (exploratory): minimum FDR 0.413; top nominal
  CD56bright NK (p = 0.036, higher in High), Neutrophil (p = 0.039) and
  Immature B cell (p = 0.044), both lower in High.
- For reference, the old all-794 analysis also had no FDR-significant
  difference: CIBERSORT min FDR 0.388 (T cells gamma delta p = 0.032),
  ssGSEA29 min FDR 0.119 (TIL p = 0.0041, Neutrophils p = 0.011,
  Macrophages p = 0.013). Thus the lack of significant immune differences
  is not simply caused by the time-point mixing; correcting the cohort
  confirms a weak/null immune-composition signal with these signatures.

## Files

- `scripts/21_prepare_immune_baseline.R`: baseline pair construction and
  curated tables
- `scripts/22_plot_immune_baseline.R`: three figures (CIBERSORT, ssGSEA29,
  marker28)
- Curated tables in `data/curated/`:
  - `immune_baseline_pairs.tsv` (326 pairs with clinical/site/batch/date)
  - `immune_baseline_cibersort_scores.tsv` and `..._stats.tsv`
  - `immune_baseline_cibersort_qc.tsv`
  - `immune_baseline_ssgsea29_scores.tsv` and `..._stats.tsv`
  - `immune_baseline_marker28_scores.tsv` and `..._stats.tsv`
  - `immune_cohort_audit.tsv` (old 794 vs baseline 326 counts)
  - `immune_old_all794_cibersort_stats.tsv`,
    `immune_old_all794_ssgsea29_stats.tsv` (comparison)
- Figures:
  - `results/figures/immune_baseline_cibersort.png/pdf`
  - `results/figures/immune_baseline_ssgsea29.png/pdf`
  - `results/figures/immune_baseline_marker28.png/pdf`

## Limitations and possible next steps

- CIBERSORT QC is modest (median correlation 0.34); alternative
  deconvolution (MCP-counter, quanTIseq, xCell, EPIC) or the original
  study's non-tumor/plasma-cell-subtracted expression is preferable before
  concluding that no immune difference exists.
- The current CIBERSORT/ssGSEA matrices were computed before subsetting;
  a clean baseline-only CIBERSORT run would require the CIBERSORT package
  (not installed in this environment).
- Batch/site/ISS/age/sex adjustments, survival association of immune
  scores, and the 5 original-study immune clusters were not tested here;
  the primary baseline group comparison is null.
