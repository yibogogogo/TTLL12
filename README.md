# TTLL12 in multiple myeloma — transcriptomic, survival and bone-marrow microenvironment analyses

Re-analysis of TTLL12 in multiple myeloma (MM) using public cohorts:
GSE39754, GEP (HD/MGUS/SMM/MM), GSE24080, MMRF-COMPASS, GSE136337 (CD138+
plasma cells) and GSE136324 (paired whole bone marrow, WBM). This repository
contains the complete R pipeline, curated derived tables, figures and methods
notes for:

- TTLL12 differential expression, volcano, boxplots and stage comparisons;
- Venn, Mime1 feature screening, 9-gene heatmap and five survival curves;
- GSVA, WGCNA (MMRF-COMPASS) and PPI network reconstruction;
- paired baseline GSE136337/GSE136324 immune-infiltration audit;
- multi-method WBM microenvironment analysis, extended “Astra-plan”
  cross-compartment analyses, and falsification/sensitivity checks.

## Current evidence summary (updated 2026-12-23)

The project now has a clear separation between what is supported and what is
only exploratory. Details and caveats are in `docs/` and summarized below.

| Tier | Updated conclusion |
|---|---|
| High confidence | TTLL12 is higher in MM plasma cells than healthy donor plasma cells; the GSE136337/GSE136324 baseline pairing audit is correct (326 paired baseline patients, same sampling dates); old immune analysis incorrectly pooled 794 WBM samples including 468 post-baseline samples; `pcflow`/`pc_combest` post values are baseline-propagated; TTLL12 High/Low has no FDR-significant immune score difference in baseline WBM. |
| Medium confidence (observational, internally validated) | CD138+ RNA/ribosome/RNP biosynthetic programs are negatively coupled to WBM granulopoiesis/erythropoiesis/hematopoietic programs in the 326 paired baseline samples; the signal survives PC spline adjustment and removal of shared genes for most pairs (124 robust pairs; 111/124 remain after removing shared genes). |
| Medium confidence (observational, no external validation) | WBM granulopoiesis and xCell Eosinophils are associated with better PFS/OS after PC spline + b2m adjustment; C-index increments are small (0.003–0.012). |
| Revised interpretation | The previously reported “Type17” marker score is not Th17-specific: a canonical 11-gene Th17 signature is null, while the Type17 score tracks granulopoiesis/erythroid/iron-heme programs. Treat it as a hematopoietic/myeloid marker program, not Th17 abundance. |
| Low / hypothesis only | CD8 T-cell × TTLL12 PFS interaction (PH p=0.034; categorical TTLL12-group interaction p=0.193); nominal longitudinal TTLL12 recovery signals (no FDR<0.05); approximate tumor subtraction and deconvolution proxies. |

**What this repository does *not* establish**: TTLL12 single-gene regulation
of the bone-marrow microenvironment, causality of any immune association,
or a validated clinical biomarker. The mechanistic TTLL12 axis remains
intracellular ribosome biogenesis / RNP assembly / stress adaptation, to be
tested experimentally.

## Detailed results and analysis history

TTLL12 is higher in newly diagnosed MM than in healthy donor plasma cells
(limma, MM vs healthy donor):

- log2 fold change = **2.113** (≈ 4.3-fold)
- moderated t = 13.03
- BH-adjusted P = **3.99e-25**

Dataset: 176 CD138-purified bone marrow plasma cells from GSE39754
(6 healthy donors, 170 newly diagnosed MM; GPL5175).

Across all 17,804 tested genes: 11,902 have adj.P.Val < 0.05;
3,067 have adj.P.Val < 0.05 and |logFC| > 1 (2,034 up, 1,033 down).

Boxplots (Welch two-sample t-test on log2 expression, stars: ** p < 0.01):

- GSE39754: CON (n = 6) median 6.59 vs MM (n = 170) median 9.05, p = 0.0043
- GEP: HD (n = 22) median 9.40 vs MM (n = 414) median 9.73, p = 0.0018
- GEP disease stages vs MM: HD ** (p = 0.0018), MGUS *** (p = 8.78e-4),
  SMM * (p = 0.0351); MM group = 414 MM samples after excluding the
  145-sample MY group (see `docs/methods_boxplot_gep_stage.md`)
- Venn (GSE39754 DEGs vs AAGs): 337 DEGs only, **65 overlapping**
  (including TTLL12), 3,219 AAGs only (9.3% / 1.8% / 88.9% of the 3,621
  gene union)
- Mime1 feature screening (GSE24080 Dataset1, 559 samples, 18 ML methods,
  65 DEG∩AAG candidates): **9 selected genes**; 6 selected by all 18
  methods (KLHL20, NOD2, PIAS3, SH3BP2, SLC24A3, TTLL12) and 3 by 16
  methods (BIRC3, PPA1, SUMO1). The 9-gene figure corresponds to
  `res.feature.all` (GSE24080), not GSE136337 (whose saved result has only
  4 genes).
- GSE39754 heatmap of the same 9 genes (row z-score, CON vs MM annotation)
  reproduces the original pheatmap style (blue-white-red, no clustering).
- Survival (optimal cutpoint `maxstat` log-rank, Cox HR High vs Low):
  - GSE136337 PFS: Low 383 / High 43, p = 0.004, HR = 1.93 (1.22-3.05)
  - GSE24080 EFS: Low 367 / High 41, p < 0.0001, HR = 2.43 (1.54-3.85)
  - GSE24080 OS: Low 330 / High 78, p = 0.0015, HR = 1.82 (1.25-2.64)
  - GSE136337 OS: Low 267 / High 159, p = 0.0027, HR = 1.55 (1.16-2.08)
  - MMRF OS: Low 283 / High 481, p = 0.0056, HR = 1.64 (1.15-2.34)
- GSVA (GSE136337, TTLL12 High vs Low, 16,213 GO terms): 17 selected
  pathways in 6 modules are all significant (limma BH adj.P < 0.001);
  ribosome biogenesis, de novo IMP/AMP synthesis, CCT/TriC chaperonin and
  Cajal-body RNP localization are higher in High; ER protein folding,
  UPR-ERAD and autophagy are lower in High.
- WGCNA (MMRF-COMPASS, 859 expression samples, 16,511 genes, 63 modules):
  TTLL12 is in the 725-gene blue module; TOM heatmap, module-trait heatmap,
  MM-GS scatter and blue-module GO enrichment were reconstructed. Legacy
  figures used positional (misaligned) trait pairing; both legacy and
  corrected versions are included. PPI network: 42 nodes / 41 edges.
- Immune infiltration audit (GSE136337 CD138+ ↔ GSE136324 WBM): the pairing
  is the same-patient cohort, but the old analysis merged **794 WBM samples
  from 401 patients**, including 468 post-treatment time points. Restricting
  to baseline 1:1 same-date pairs gives **326 patients** (Low 204 / High
  122). On these 326 baseline pairs, CIBERSORT LM22, 29 ssGSEA signatures
  and an exploratory 28-cell marker score show **no BH-FDR < 0.05**
  difference (min FDR 0.664 / 0.631 / 0.413); CIBERSORT fit is modest
  (median correlation 0.337). Details in
  `docs/methods_immune_baseline.md`.
- WBM microenvironment multi-method analysis (GSE136324: 867 WBM samples,
  436 patients, 8 time points; **354 baseline samples/354 patients**;
  baseline 153 OS / 190 PFS events): 28-cell and 29-signature scores were
  computed by ssGSEA (validated r=1.000 against old GSVA scores), mean-z and
  rank-mean; CIBERSORT LM22 was compared as an orthogonal method. Scores are
  strongly confounded by **plasma-cell content** (e.g., Macrophage rho -0.72,
  Neutrophil -0.69, Type17 -0.44 vs `pcscorebiopsy`) and **site/batch**
  (many FDR<0.05); CIBERSORT (median corr 0.337) is discordant with marker
  scores. TTLL12 High/Low shows **0 FDR-significant** features in every
  method. An initial survival candidate was the 25-gene **Type 17 T-helper
  marker score** (ssGSEA OS HR 0.740, PFS HR 0.730); however later
  decomposition showed that it is **not Th17-specific** (canonical 11-gene
  Th17 signature null) and instead tracks hematopoietic/myeloid programs.
  Details in `docs/methods_wbm_microenv.md` and
  `docs/methods_falsification_checks.md`.
- Full Astra-plan follow-up (`docs/methods_wbm_full_directions.md`):
  - audit: `pcflow`/`pc_combest` post-treatment values equal baseline in
    360/360 and 347/347 comparisons (propagated baseline values, not usable
    longitudinally); `monthspfs` vs `monthspfs.ar` differ in 2/867 samples.
  - CD138+↔WBM cross-compartment: 410 raw-FDR<0.05, 131 partial-FDR<0.05,
    402 permutation-FDR<0.05; 124 pairs pass all three. Strongest include
    tumor amino-acid metabolism ↔ WBM amino-acid metabolism (rho=0.57) and
    tumor RNA/ribosome/RNP programs ↔ WBM granulopoiesis/erythropoiesis
    (rho≈-0.32 to -0.38; partial≈-0.2). TTLL12 single-gene coupling is weak
    (no FDR<0.05). First CCA r=0.806, permutation p=0.005.
  - orthogonal deconvolution proxies (MCP-counter marker mean; xCell/EPIC/
    quanTIseq signature proxies; CIBERSORT; marker28): moderate method
    concordance (e.g., MCPcounter–xCell median rho=0.73; CIBERSORT vs other
    methods 0.08–0.33); no consistent TTLL12 association after FDR.
  - longitudinal TTLL12×timepoint change models and LME (B/C/F/H):
    no FDR<0.05; nominal top F/C-timepoint hematopoiesis signals (small n).
  - survival interaction screen: only MCPcounter CD8 T cells × TTLL12 PFS
    passed the initial FDR screen (interaction HR 1.23, 1.07–1.42, p=0.0032,
    FDR=0.032). Falsification found PH-assumption violation (p=0.034) and a
    non-significant categorical TTLL12-group interaction (p=0.193), so this
    is retained only as an exploratory hypothesis.
  - Type17 decomposition: canonical 11-gene Th17 signature is null
    (OS HR 0.985, PFS 0.922); Type17 score instead tracks granulopoiesis/
    erythropoiesis/iron-heme programs (rho≈0.5–0.7), so it is not Th17-
    specific.
  - new survival screen: 38 FDR<0.05 associations. After PC-spline + b2m
    adjustment, WBM granulopoiesis (PFS HR 0.807, p=0.0058) and xCell
    Eosinophils (PFS HR 0.725, p=0.00064) remain significant, but the
    C-index increment is small (0.003–0.012); HSPC differentiation is adverse
    (PFS HR 1.336 initially, adjusted 1.319). These are internally
    cross-method/adjustment-consistent but not externally validated.
- Falsification checks (`docs/methods_falsification_checks.md`):
  - PC-score spline adjustment: all 124 robust cross-compartment pairs keep
    FDR<0.05; median |rho| 0.260→0.190; PC-tertile sign consistent 121/124.
  - removing genes shared by both gene sets: 45/124 pairs had shared genes;
    111/124 keep FDR<0.05; 3 sign flips (amino-acid/glutamine same-pathway
    pairs and ER-stress vs type I IFN).
  - TTLL12 WGCNA blue-module score recovers moderate negative correlation
    with granulopoiesis/granulocyte differentiation (rho≈-0.22), unlike
    TTLL12 single gene (near zero); module-level, not TTLL12-specific.
  - CD8 T-cell × TTLL12 PFS interaction is not robust: PH p=0.034; TTLL12
    high/low × CD8 interaction p=0.193; continuous bootstrap CI 1.08–1.43
    but hypothesis-level only.
  - granulopoiesis/eosinophil survival remains after PC spline+b2m
    adjustment (granulopoiesis PFS HR 0.807, p=0.0058; eosinophils 0.725,
    p=0.00064), but C-index increment is small (0.003–0.012).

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
4. **`scripts/04_prepare_gep.R`**
   - Reads the two GEP matrices (HD/MGUS/SMM and MM; local, not committed),
     splits ` /// ` multi-gene rows, averages duplicate symbols, merges the
     two matrices (21,205 symbols × 492 samples), and extracts TTLL12 as
     `log2(intensity + 1)` (no extra normalization, matching the original
     saved GEP vector to < 6e-8).
5. **`scripts/05_boxplot_ttll12_gse39754_gep.R`**
   - Two-panel boxplot: GSE39754 (CON vs MM) and GEP (HD vs MM), with
     jittered points, n labels, Welch t-test significance brackets.
   - Statistics exported to `results/tables/ttll12_boxplot_stats.tsv`.
6. **`scripts/06_boxplot_gep_stage.R`**
   - Four-stage GEP boxplot: HD (22), MGUS (44), SMM (12), MM (414),
     with brackets vs MM.
   - Statistics exported to `results/tables/ttll12_gep_stage_stats.tsv`.
7. **`scripts/07_venn_deg_aag.R`**
   - Venn diagram of the 402 GSE39754 DEGs (lfc2 set) and 3,284 AAGs.
   - Counts exported to `results/tables/venn_gse39754_deg_aag_counts.tsv`.
8. **`scripts/08_mime1_gse24080_screen.R`** (optional; requires Mime1)
   - Re-runs `Mime1::ML.Corefeature.Prog.Screen` on the curated GSE24080
     Dataset1 input (63 genes present of 65 candidates; mode "all",
     nodesize = 5, seed = 5201314).
   - The curated result was imported from the original saved workspace.
9. **`scripts/09_plot_mime1_gse24080.R`**
   - Reproduces the combined figure: UpSet plot of the 18 ML methods
     (left) + frequency of top 9 selected genes (right).
   - Statistics exported to `results/tables/mime1_gse24080_*.tsv`.
10. **`scripts/10_heatmap_gse39754_selected_genes.R`**
    - pheatmap of the 9 selected genes across GSE39754 (CON vs MM),
      row-scaled, blue-white-red, no clustering.
11. **`scripts/11_prepare_survival_data.R`**
    - Extracts TTLL12 + survival time/event from the five local survival
      datasets, computes the optimal cutpoint via `maxstat.test`
      (the `survminer::surv_cutpoint` rule), and writes curated tables.
12. **`scripts/12_plot_survival_curves.R`**
    - Individual Kaplan-Meier figures for GSE136337 PFS, GSE24080 EFS,
      GSE24080 OS, GSE136337 OS and MMRF OS (log-rank p + Cox HR).
13. **`scripts/13_prepare_gsva_data.R`**
    - Rebuilds the limma table from the saved GSVA score matrix and exports
      curated scores/stats for the 17 selected pathways.
14. **`scripts/14_plot_gsva_pathway_barplot.R`**
    - High-Low GSVA score difference bar plot with 95% CI error bars,
      6 grouped pathway modules and significance stars.
15. **`scripts/15_prepare_wgcna_mmrf.R`**
    - Final MMRF WGCNA network (63 modules, blue 725 genes), ME/trait/GS
      tables, GO enrichment and PPI curated tables.
16–20. **WGCNA figures**: TOM heatmap, MM-GS scatter (legacy + corrected),
    module-trait heatmaps (legacy + corrected), GO dot plot, PPI network.
21. **`scripts/21_prepare_immune_baseline.R`**
    - Audits GSE136337/GSE136324 pairing and extracts 326 baseline paired
      WBM samples; writes CIBERSORT, ssGSEA29, marker28 and audit tables.
22. **`scripts/22_plot_immune_baseline.R`**
    - Draws baseline CIBERSORT, ssGSEA29 and marker28 figures.
23. **`scripts/23_build_wbm_microenv_scores.R`**
    - Builds baseline-standardized 28-cell/29-signature scores (ssGSEA,
      mean-z, rank-mean) and CIBERSORT table for all 867 WBM samples;
      validates ssGSEA against old GSVA and exports method concordance.
24. **`scripts/24_analyze_wbm_microenv.R`**
    - Plasma/clinical associations, univariate Cox, Type17 adjusted
      models/validation (split-half, bootstrap, site, leave-one-gene-out),
      longitudinal A->B analysis.
25. **`scripts/25_plot_wbm_microenv.R`**
    - Type17 forest/KM/method scatter, method concordance and longitudinal
      change figures.
26. **`scripts/26_build_mm_deep_features.R`**
    - CD138+ and WBM extended programs (MSigDB C2/C5 + curated niche panels),
      MCP-counter/xCell/EPIC/quanTIseq proxies, approximate tumor subtraction,
      PC-residual scores, ligand-receptor and audit tables.
27. **`scripts/27_cross_compartment_and_niche.R`**
    - Cross-compartment raw/partial/permutation correlations, CCA, ridge and
      niche-focused tables.
28. **`scripts/28_deconvolution_tumor_subtraction.R`**
    - Canonical cell-type cross-method concordance, deconvolution vs plasma-
      cell/TTLL12, and raw/pseudo/residual subtraction comparisons.
29. **`scripts/29_longitudinal_recovery.R`**
    - TTLL12 × post-treatment change-score models and lme mixed-model
      sensitivity.
30. **`scripts/30_survival_interaction_type17_hematopoiesis.R`**
    - Cox interaction screen, Type17 gene/subscore/alternative-Th17
      decomposition, hematopoiesis and lab correlations.
31. **`scripts/31_adjusted_survival.R`**
    - Adjusted survival for all new WBM/deconvolution scores.
32. **`scripts/32_plot_deep_results.R`**
    - Figures for the above directions.
33. **`scripts/33_falsification_checks.R`**
    - PC-spline/tertile, shared-gene removal, blue-module, CD8-interaction
      and granulocyte survival falsification checks.
34. **`scripts/34_plot_falsification.R`**
    - Falsification summary figures.

The processed matrix (17,804 × 176) and the 11,902-gene limma result match
the original local analysis to floating-point precision
(max |Δ logFC| < 1e-13), confirming the reconstruction is faithful.
The reconstructed GEP matrix (21,205 × 492) matches the original merged
matrix to < 2e-11, and the TTLL12 vector matches the original log2 vector
to < 6e-8.

See `docs/methods_gse39754.md`, `docs/methods_boxplot_gse39754_gep.md`,
`docs/methods_boxplot_gep_stage.md`, `docs/methods_venn_deg_aag.md`, and
`docs/methods_mime1_gse24080.md`, and
`docs/methods_heatmap_gse39754_selected_genes.md`, and
`docs/methods_survival_ttll12.md`, `docs/methods_gsva_ttll12.md`, and
`docs/methods_wgcna_mmrf.md`, `docs/methods_immune_baseline.md`,
`docs/methods_wbm_microenv.md`, `docs/methods_wbm_full_directions.md`, and
`docs/methods_falsification_checks.md`
for details and `data/README.md` for inputs.

## Repository layout

```
scripts/    R pipeline (01 prepare -> 02 limma -> 03 volcano; 04 GEP -> 05/06 boxplots;
            07 Venn DEGs vs AAGs; 08 Mime1 re-run (optional) -> 09 Mime1 figure;
            10 GSE39754 selected-gene heatmap; 11 survival data -> 12 survival curves;
            13 GSVA data -> 14 GSVA pathway bar plot; 15 WGCNA data -> 16-20 WGCNA figures;
            21 immune baseline data -> 22 immune baseline figures;
            23 WBM scores -> 24 WBM analysis -> 25 WBM figures;
            26 deep features -> 27-31 direction analyses -> 32 deep figures;
            33 falsification checks -> 34 falsification figures)
docs/       methods notes
data/       raw/processed git-ignored; curated/ derived tables committed
results/
  tables/   limma result tables (.tsv.gz)
  figures/  gse39754_volcano.*, ttll12_boxplot_gse39754_gep.*,
            ttll12_boxplot_gep_stage.*, venn_gse39754_deg_aag.*,
            mime1_gse24080_feature_selection.*
env/        input checksums, session info
```

## Requirements

R (>= 4.2) with:

- `GEOquery` (Bioconductor)
- `limma` (Bioconductor)
- `stringr`
- `ggplot2`, `ggrepel`, `dplyr`
- `ggvenn` (Venn figure), `UpSetR`, `DOSE`, `patchwork`, `png` (Mime1 figure)
- `pheatmap` (GSE39754 heatmap)
- `survival`, `maxstat` (survival curves and optimal cutpoints)
- `WGCNA`, `clusterProfiler`, `org.Hs.eg.db`, `igraph`, `ggraph`, `gplots`
  (WGCNA and network figures; `AnnotationDbi`/`DBI` for org.Hs.eg.db)
- `Biobase` (GSE136324 phenotype/expression objects read from immune/.RData)
- `Hmisc`, `nlme` (extended WBM cross-compartment correlations and
  longitudinal mixed-model sensitivity)
- `Mime1` (optional, only for `scripts/08_mime1_gse24080_screen.R`)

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
export TTLL12_GEP_DIR=/path/to/gep                  # not committed (large)
export TTLL12_SURVIVAL_DIR=/path/to/survival        # not committed (large)
export TTLL12_GSVA_RDATA=/path/to/GSVA/.RData      # not committed (large)
export TTLL12_WGCNA_DIR=/path/to/WGCNA              # not committed (large)
export TTLL12_IMMUNE_DIR=/path/to/immune            # not committed (large)
bash scripts/run_all.sh
```

or run the three scripts individually:

```bash
Rscript scripts/01_prepare_gse39754.R .
Rscript scripts/02_diff_limma_gse39754.R .
Rscript scripts/03_volcano_gse39754.R .
Rscript scripts/04_prepare_gep.R .
Rscript scripts/05_boxplot_ttll12_gse39754_gep.R .
Rscript scripts/06_boxplot_gep_stage.R .
Rscript scripts/07_venn_deg_aag.R .
Rscript scripts/09_plot_mime1_gse24080.R .
Rscript scripts/10_heatmap_gse39754_selected_genes.R .
Rscript scripts/11_prepare_survival_data.R .
Rscript scripts/12_plot_survival_curves.R .
Rscript scripts/13_prepare_gsva_data.R .
Rscript scripts/14_plot_gsva_pathway_barplot.R .
Rscript scripts/15_prepare_wgcna_mmrf.R .
Rscript scripts/16_plot_wgcna_mmrf_tom.R .
Rscript scripts/17_plot_wgcna_mmrf_scatter.R .
Rscript scripts/18_plot_wgcna_mmrf_module_trait.R .
Rscript scripts/19_plot_wgcna_mmrf_go.R .
Rscript scripts/20_plot_wgcna_mmrf_ppi_network.R .
Rscript scripts/21_prepare_immune_baseline.R .
Rscript scripts/22_plot_immune_baseline.R .
Rscript scripts/23_build_wbm_microenv_scores.R .
Rscript scripts/24_analyze_wbm_microenv.R .
Rscript scripts/25_plot_wbm_microenv.R .
Rscript scripts/26_build_mm_deep_features.R .
Rscript scripts/27_cross_compartment_and_niche.R .
Rscript scripts/28_deconvolution_tumor_subtraction.R .
Rscript scripts/29_longitudinal_recovery.R .
Rscript scripts/30_survival_interaction_type17_hematopoiesis.R .
Rscript scripts/31_adjusted_survival.R .
Rscript scripts/32_plot_deep_results.R .
Rscript scripts/33_falsification_checks.R .
Rscript scripts/34_plot_falsification.R .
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
| `results/tables/ttll12_boxplot_stats.tsv` | boxplot Welch t-test statistics |
| `results/tables/ttll12_gep_stage_stats.tsv` | GEP stage boxplot statistics |
| `results/figures/gse39754_volcano.pdf` | vector figure |
| `results/figures/gse39754_volcano.png` | 300 dpi raster figure |
| `results/figures/ttll12_boxplot_gse39754_gep.pdf` | two-panel boxplot (vector) |
| `results/figures/ttll12_boxplot_gse39754_gep.png` | two-panel boxplot (300 dpi) |
| `results/figures/ttll12_boxplot_gep_stage.pdf` | GEP disease-stage boxplot (vector) |
| `results/figures/ttll12_boxplot_gep_stage.png` | GEP disease-stage boxplot (300 dpi) |
| `results/tables/venn_gse39754_deg_aag_counts.tsv` | Venn region counts and percentages |
| `results/figures/venn_gse39754_deg_aag.pdf` | DEG/AAG Venn diagram (vector) |
| `results/figures/venn_gse39754_deg_aag.png` | DEG/AAG Venn diagram (300 dpi) |
| `results/tables/mime1_gse24080_gene_frequency.tsv` | 9 selected genes and selection frequency |
| `results/tables/mime1_gse24080_pattern_summary.tsv` | shared-selection patterns (6 genes × 18 methods; 3 × 16) |
| `results/figures/mime1_gse24080_feature_selection.pdf` | Mime1 feature-selection figure |
| `results/figures/mime1_gse24080_feature_selection.png` | Mime1 feature-selection figure (300 dpi) |
| `results/figures/gse39754_selected_genes_heatmap.pdf` | 9-gene GSE39754 heatmap (vector) |
| `results/figures/gse39754_selected_genes_heatmap.png` | 9-gene GSE39754 heatmap (300 dpi) |
| `results/tables/survival_ttll12_summary.tsv` | survival cutpoints, group counts, log-rank p, Cox HR/CI |
| `results/figures/survival_ttll12_*.pdf` | 5 individual survival curves (vector) |
| `results/figures/survival_ttll12_*.png` | 5 individual survival curves (300 dpi) |
| `results/figures/gsva_ttll12_gse136337_pathway_barplot.pdf` | GSVA difference bar plot (vector) |
| `results/figures/gsva_ttll12_gse136337_pathway_barplot.png` | GSVA difference bar plot (300 dpi) |
| `results/figures/wgcna_mmrf_tom_heatmap.*` | TOM heatmap (700 selected genes) |
| `results/figures/wgcna_mmrf_mm_gs_*_legacy.*` / `*_corrected.*` | Blue-module MM-vs-GS scatters |
| `results/figures/wgcna_mmrf_module_trait_legacy.*` / `*_corrected.*` | 63-module x 2-trait heatmaps |
| `results/figures/wgcna_mmrf_blue_go_dotplot.*` | Blue-module GO enrichment dot plot |
| `results/figures/ppi_ttll12_network.*` | TTLL12 PPI network (42 nodes) |
| `results/figures/immune_baseline_cibersort.*` | CIBERSORT LM22 baseline paired WBM (n=326) |
| `results/figures/immune_baseline_ssgsea29.*` | 29 ssGSEA immune signatures baseline paired WBM |
| `results/figures/immune_baseline_marker28.*` | Exploratory 28-cell marker score baseline paired WBM |
| `results/tables/wbm_assoc_plasma.tsv` | WBM score vs plasma-cell content correlations |
| `results/tables/wbm_assoc_clinical.tsv` | WBM score vs TTLL12/ISS/GEP/TC/site/batch tests |
| `results/tables/wbm_cox_univariate.tsv` | WBM score univariate Cox (OS/PFS) across methods |
| `results/tables/wbm_type17_models.tsv` | Type17 adjusted Cox models |
| `results/tables/wbm_type17_validation.tsv` | Type17 split-half/site/bootstrap/PH/KM metrics |
| `results/tables/wbm_longitudinal_A_to_B.tsv` | Paired baseline->post-induction score changes |
| `results/figures/wbm_type17_forest.*` | Type17 cross-method/cross-adjustment forest |
| `results/figures/wbm_type17_km_os.*` / `_pfs.*` | Type17 tertile KM curves |
| `results/figures/wbm_type17_method_scatter.*` | Type17 score agreement across methods |
| `results/figures/wbm_method_concordance.*` | Scoring method and CIBERSORT concordance |
| `results/figures/wbm_longitudinal_top28.*` / `_top29.*` | Top treatment-induced changes |
| `results/tables/deep_cross_compartment_*.tsv` | Raw/partial/permutation cross-compartment correlations |
| `results/tables/deep_deconv_*.tsv` | Multi-method deconvolution concordance and TTLL12/PC correlations |
| `results/tables/deep_subtraction_*.tsv` | Approximate tumor-subtraction and PC-residual comparisons |
| `results/tables/deep_longitudinal_*.tsv` | TTLL12 × time-point change/LME analyses |
| `results/tables/deep_interaction_cox.tsv` | TTLL12 × microenvironment survival interaction screen |
| `results/tables/deep_type17_*.tsv` | Type17 gene/subscore/alternative-signature decomposition |
| `results/tables/deep_hematopoiesis_*.tsv` | Hematopoiesis cross-compartment and lab associations |
| `results/tables/deep_survival_new_scores.tsv` / `deep_survival_adjusted_new.tsv` | New score univariate/adjusted survival |
| `results/figures/deep_*.png/pdf` | Extended-direction figures |
| `results/tables/deep_falsify_*.tsv` | Falsification checks (PC spline, shared genes, module, CD8, granulocyte) |
| `results/figures/deep_falsify_*.png/pdf` | Falsification-check figures |

## Notes and limitations

- Raw expression data and the GPL5175 annotation table are not committed.
  The pipeline pulls GSE39754 via `GEOquery`; supply the GPL5175 text
  annotation via `TTLL12_GPL_FILE` (see `data/README.md`).
- GEP raw matrices are local files and are not committed; supply them via
  `TTLL12_GEP_DIR` (see `data/README.md`). GEP TTLL12 values use
  `log2(intensity + 1)` without additional normalization, as in the
  original saved `log2data_GEP_TTLL12only_ready2compare.Rdata`.
- The healthy-donor group is small (n = 6) compared with MM (n = 170);
  results are observational group comparisons, not causal claims.
- Significance uses BH-adjusted P < 0.05; the volcano plot additionally uses
  |logFC| > 1.
