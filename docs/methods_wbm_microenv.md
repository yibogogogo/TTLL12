# Methods — GSE136324 whole-marrow bulk: sample audit, multi-method scoring and cross-validation

## 1. Cohort and applicability

### 1.1 Sample inventory and pairing

- **GSE136324** is the **whole bone marrow (WBM)** series from the same
  multiple myeloma study as GSE136337 (CD138+ plasma cells). It contains
  **867 WBM samples from 436 patients** with eight sampling point groups:

| point group | n |
|---|---:|
| A_BeforeTreatment | 354 |
| B_PostTreatmentPreTransplant | 245 |
| C_PostTransplantPreConsolidation | 62 |
| D_PostTransplantPreMaintenance | 7 |
| E_PostTransplantNoMaintenance | 14 |
| F_PostConsolidationPreMaintenance | 41 |
| G_PostConsolidationNoMaintenance | 10 |
| H_PostStartMaintenance | 134 |

- The **354 baseline WBM samples are from 354 unique patients** (one sample
  per patient; all `narrow_include = 1`, `wide_pointoutlier = 0`). They have
  complete OS/PFS follow-up: **153 OS events** and **190 PFS events**.
  Baseline clinical data: ISS I/II/III = 146/110/95 (3 missing), TC molecular
  subtype CD-1/CD-2/HY/LB/MF/MS/PR = 27/45/8/2/66/78/128, processed site
  MIRT 268 / Signal Genetics 86.
- **GSE136337** has 426 baseline CD138+ samples (all newly diagnosed MM).
  Matching to baseline WBM by `fnpatid` gives **326 unique 1:1 pairs**
  (Low 204 / High 122), with identical WBM/CD138+ sampling dates for all
  326 pairs. CIBERSORT is available for these 326 baseline samples.
- The original immune script instead merged GSE136337 with **all 794 WBM
  samples from 401 patients**, including **468 post-baseline samples** and
  1-5 samples per patient. That is not a baseline paired analysis; the
  corrected baseline subset (326 paired, 354 total baseline WBM) is used
  here.
- GSE136324 metadata column `cluster` (CD-1, CD-2, HY, LB, MF, MS, PR) is
  the **TC molecular subtype of myeloma**, not an immune-microenvironment
  cluster; it is used here only as a tumour molecular covariate.

### 1.2 Applicability findings (why pooling/one method is insufficient)

- **Time point matters**: in 189 patients with both baseline (A) and
  post-induction/pre-transplant (B) WBM, paired changes are large and highly
  significant (Table `wbm_longitudinal_A_to_B.tsv`; examples below).
  Baseline and post-treatment WBM therefore cannot be pooled as independent
  baseline samples.
- **Plasma-cell content dominates WBM bulk scores**: many "immune" scores
  are strongly negatively correlated with the expression-based plasma-cell
  score `pcscorebiopsy` (e.g., 28-cell ssGSEA Macrophage rho = -0.72,
  Neutrophil -0.69, Immature DC -0.66, Memory B -0.62, Type17 -0.44;
  CIBERSORT Plasma cells rho = +0.55). Flow plasma-cell % is missing in 34
  baseline samples and also correlates negatively with many immune scores.
- **Technical site/batch affects scores**: 17/28 28-cell ssGSEA scores and
  10/22 CIBERSORT cell types differ significantly by processed site
  (BH-FDR < 0.05); e.g., Type17 score site p = 2.3e-7. Site must be adjusted
  or stratified in any association model.
- **CIBERSORT quality is modest and method-discordant**: baseline
  CIBERSORT correlation median 0.337, RMSE median 0.952. Against the
  28-cell marker ssGSEA, selected cell-type pairs range from r = 0.77
  (Neutrophil) to r = -0.57 (Memory B); median r = -0.05 across 18 pairs.
  CIBERSORT and marker-set scores should not be treated as interchangeable.
- **Clinical/tumour associations are pervasive**: baseline WBM scores differ
  strongly by TC subtype (all 28 28-cell ssGSEA scores FDR < 0.05), ISS
  (17/28), GEP high-risk (8/28), and site/batch. These associations may
  partly reflect plasma-cell content/tumour biology; they are descriptive,
  not evidence of an independent immune effect.

## 2. Multi-method scoring

All score matrices are in `data/curated/wbm_scores*.tsv`; scores for methods
1-3 were scaled to baseline (354 samples) mean 0 / SD 1 for all 867 samples,
so HRs are per baseline SD.

1. **ssGSEA** of the **28 CellReports/mmc3 immune cell types**
   (`genesets` 28 x marker genes; custom implementation alpha = 0.25).
   The implementation is validated against the old GSVA ssGSEA matrix for
   **29 signatures**: Pearson r = **1.000** for all 29 signatures (range
   0.999999-1.000000). `CD8+ T cells`, `NK cells`, `T helper cells` are
   single-gene signatures and are scored using the same ssGSEA formula.
2. **ssGSEA of 29 immune signatures** (16+13 workbook, `ssGSEA-PMID30594216-Signature-16+13.xlsx`)
   using the same validated implementation.
3. **Marker mean z-score** for the 28 sets and 29 signatures (each gene
   scaled across all 867 samples; score = mean marker z per sample).
4. **Marker rank-mean score** for the 28 sets (mean within-sample rank of
   marker genes).
5. **CIBERSORT LM22** from the existing old result matrix (794 matched WBM
   samples; baseline 326, 22 cell types; QC as above).
6. Composite exploratory scores from 28 sets: myeloid mean (MDSC, DC,
   macrophage, eosinophil, mast, monocyte, neutrophil) and lymphoid mean
   (T/B/NK/NKT), used only for Type17 independence models.

Method concordance (per-feature Pearson r): ssGSEA vs mean-z median 0.856
(0.59-0.99, 57 features); ssGSEA vs rank-mean median 0.989
(0.90-1.00, 28); mean-z vs rank-mean median 0.833 (0.64-0.97, 28). Thus
marker-based scoring algorithms are highly consistent with each other,
while CIBERSORT is the discordant method.

## 3. Association and survival analyses

- Clinical association tests (baseline): Wilcoxon for two-group variables
  (TTLL12, GEP) and Kruskal-Wallis for multi-level variables (ISS, TC
  subtype, site, batch), BH-FDR within method x endpoint.
- Survival: Cox proportional hazards per baseline SD for every feature,
  method and endpoint (OS/PFS); BH-FDR within method x endpoint. Adjusted
  models include PC score, ISS, age, sex, site, and in sensitivity also
  flow PC% and GEP risk. PH assumption checked with `cox.zph`.
- Longitudinal: paired Wilcoxon signed-rank for baseline (A) to
  post-induction/pre-transplant (B), n = 189 patients; scores expressed in
  baseline SD units; BH within method.
- Full tables: `results/tables/wbm_assoc_plasma.tsv`,
  `wbm_assoc_clinical.tsv`, `wbm_cox_univariate.tsv`,
  `wbm_longitudinal_A_to_B.tsv`, `wbm_longitudinal_pc.tsv`.

## 4. Key results

### 4.1 TTLL12 High/Low is not associated with any scored immune feature

In the 326 baseline paired patients, **0 features reached BH-FDR < 0.05**
for TTLL12 High vs Low in any method: 28-cell ssGSEA, 28-cell mean-z,
28-cell rank-mean, 29-signature ssGSEA, 29-signature mean-z, and CIBERSORT.
For Type17 ssGSEA, Wilcoxon p = 0.109. This confirms the earlier negative
baseline immune analysis across all scoring approaches.

### 4.2 Strongest survival candidate: Type 17 T-helper marker score

The CellReports/mmc3 **Type 17 T-helper marker set** (25 genes: IL17A,
IL17F, IL17C, IL17RA/RC/RE, IL23A, CD40, C2CD4A/B, CA2, CEACAM3, ABCA1,
ABCB1, etc.) has a reproducible association with better OS/PFS:

| scoring method | OS HR (95% CI), p, FDR | PFS HR (95% CI), p, FDR |
|---|---|---|
| ssGSEA | 0.740 (0.632-0.867), p=1.84e-4, FDR=0.0051 | 0.730 (0.634-0.841), p=1.26e-5, FDR=3.5e-4 |
| Mean z | 0.769 (0.646-0.915), p=3.1e-3, FDR=0.087 | 0.757 (0.647-0.886), p=5.3e-4, FDR=0.0094 |
| Rank-mean | 0.730 (0.622-0.857), p=1.15e-4, FDR=0.0032 | 0.733 (0.636-0.846), p=2.17e-5, FDR=6.1e-4 |

Adjusted models for ssGSEA (Table `wbm_type17_models.tsv`):

- + PC score: OS HR 0.718 (p=1.6e-4); PFS 0.741 (p=1.3e-4).
- + PC score, ISS, age, sex, site: OS HR 0.746 (0.626-0.888, p=9.9e-4);
  PFS HR 0.770 (0.655-0.904, p=1.4e-3).
- + flow PC%, ISS, age, sex, site (n=318): OS HR 0.786 (p=0.011);
  PFS HR 0.783 (p=5.1e-3).
- + GEP risk, PC score, ISS, age, sex, site (n=324): OS HR 0.766
  (p=9.7e-3); PFS HR 0.793 (p=0.016).

Cross-validation / robustness for Type17 (Table
`wbm_type17_validation.tsv`):

- 200 stratified split-half resamples: HR direction concordant 100%;
  both halves p < 0.05 in 69.5% of splits for OS and 92% for PFS (ssGSEA),
  and similar for mean-z/rank-mean; median test p = 0.0067 / 0.0024.
- Bootstrap adjusted HR (200 reps): OS 0.745 (95% CI 0.629-0.863);
  PFS 0.769 (0.639-0.879).
- Site-stratified: MIRT (n=268) HR 0.694 OS / 0.699 PFS (p < 1e-4);
  Signal Genetics (n=86) HR 0.895 / 0.893 (p = 0.58 / 0.51); direction
  consistent, interaction p = 0.22 / 0.16; small Signal site is
  underpowered.
- Leave-one-gene-out (mean-z): OS HR range 0.758-0.783 (p 0.0018-0.0058);
  no single marker drives the result.
- PH assumption: `cox.zph` score p = 0.77 (OS), 0.82 (PFS).
- Tertile KM: OS log-rank p = 0.048; low vs high p = 0.013; PFS tertile
  p = 0.016, low vs high p = 0.0026.
- Independent of composite myeloid/lymphoid scores: OS HR 0.746
  (p=4.3e-3); PFS HR 0.757 (p=2.6e-3) in the joint model.
- Not different between TTLL12 groups (Wilcoxon p = 0.109); associated with
  ISS (p=1.6e-5), GEP risk (p=1.2e-6), TC subtype (p=6.9e-3) and site
  (p=2.3e-7).

**Interpretation caveat**: the 25-gene set is labeled "Type 17 T helper
cell" in the CellReports/mmc3 resource, but its score correlates more with
myeloid scores (activated DC rho=0.55, neutrophil 0.54, macrophage 0.48)
than with the lymphoid composite (rho=0.22). It should be reported as a
**Type17-associated marker program score**, not direct Th17 cell abundance.
External validation (independent WBM cohort, flow/cytometry or scRNA-seq)
is still needed before a cell-type claim.

### 4.3 Other PFS associations (exploratory, method-dependent)

- 29-signature ssGSEA: Macrophages HR 0.768 (p=9.2e-5, FDR=0.0027),
  Type II IFN response HR 0.763 (p=2.1e-4, FDR=0.0030), Treg HR 1.258
  (p=3.0e-3, FDR=0.029), Neutrophils HR 0.819 (p=6.2e-3, FDR=0.039),
  pDCs HR 0.821 (p=6.8e-3, FDR=0.039).
- 28-cell ssGSEA PFS: Neutrophil, Memory B, Mast, Macrophage, Activated DC,
  CD56dim NK also FDR < 0.05; mean-z results are weaker (Cox tables).
- OS: only Type17 ssGSEA/rank-mean passed FDR; all other methods have
  min FDR >= 0.09; CIBERSORT has no FDR < 0.05 for OS or PFS (OS min FDR
  0.17, PFS 0.165).
- These secondary signals are sensitive to scoring method and plasma-cell
  adjustment; they are not presented as validated cell-type effects.

### 4.4 Longitudinal applicability

In 189 paired baseline -> post-induction/pre-transplant patients, many
scores shift strongly (baseline SD units, BH-FDR): Activated B cell
-0.33 (FDR 1.2e-6), central memory CD8 T +0.24, Type 1 T helper +0.27,
Immature B -0.29, central memory CD4 +0.35, CD56dim NK +0.24, Treg +0.19;
29-signature Tfh -0.49, pDCs -0.38, Th1 -0.33, aDCs -0.27, Treg +0.23,
B cells -0.23, Macrophages +0.18. Plasma-cell expression score decreased
(median 12.18 -> 11.49, p=1.2e-10), while flow plasma-cell % (n=173) and
pc_combest (n=169) medians were unchanged (10 -> 10, 45 -> 45).
This confirms treatment time points must not be pooled with baseline for
cross-sectional immune analyses.

## 5. Files, scripts and limitations

- `scripts/23_build_wbm_microenv_scores.R`: builds metadata, 3 scoring
  methods x 28 cell types, ssGSEA/mean-z for 29 signatures, CIBERSORT table,
  method validation and QC.
- `scripts/24_analyze_wbm_microenv.R`: plasma/clinical associations,
  univariate Cox, Type17 adjusted models/validation, longitudinal analysis.
- `scripts/25_plot_wbm_microenv.R`: forest plot, KM (OS/PFS), method
  scatter, method concordance, longitudinal top changes.
- Curated tables in `data/curated/`: `wbm_samples.tsv`,
  `wbm_baseline_samples.tsv`, `wbm_cohort_summary.tsv`,
  `wbm_scores28_{ssgsea,meanz,rankmean}_z.tsv`,
  `wbm_scores29_{ssgsea,meanz}_z.tsv`, `wbm_cibersort_scores.tsv`,
  `wbm_method_validation.tsv`, `wbm_cibersort_qc_summary.tsv`,
  `wbm_cibersort_vs_marker.tsv`.
- Analysis tables in `results/tables/`: `wbm_assoc_plasma.tsv`,
  `wbm_assoc_clinical.tsv`, `wbm_cox_univariate.tsv`,
  `wbm_type17_models.tsv`, `wbm_type17_validation.tsv`,
  `wbm_type17_correlations.tsv`, `wbm_type17_leaveoneout.tsv`,
  `wbm_longitudinal_A_to_B.tsv`, `wbm_longitudinal_pc.tsv`.
- Figures in `results/figures/`: `wbm_type17_forest.*`,
  `wbm_type17_km_os.*`, `wbm_type17_km_pfs.*`,
  `wbm_type17_method_scatter.*`, `wbm_method_concordance.*`,
  `wbm_longitudinal_top28.*`, `wbm_longitudinal_top29.*`.

Limitations: single WBM cohort; site/processing effects and plasma-cell
content are major confounders; CIBERSORT QC is modest and discordant with
marker scores; no independent WBM cohort/flow/scRNA validation; Type17
marker set is not pure Th17; survival associations are observational and
should be validated in an independent cohort before mechanistic claims.
