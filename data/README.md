# Data

Raw public-dataset files and intermediate matrices are **not** committed to
this repository. Curated derived tables under `data/curated/` are committed
(see below).

## Inputs

1. **GSE39754** (GEO, Affymetrix Human Gene 1.0 ST array, GPL5175).
   Script `scripts/01_prepare_gse39754.R` pulls the series matrix with
   `GEOquery::getGEO("GSE39754", GSEMatrix = TRUE, getGPL = FALSE)` and caches
   it under `data/raw/geo/`.

2. **GPL5175 platform annotation** (`GPL5175-3188.txt`, ~87 MB) is not
   distributed here. Place it at `data/raw/GPL5175-3188.txt`, or point
   `TTLL12_GPL_FILE` to its location. It is the GEO GPL5175 annotation table
   (transcript-cluster ID, `gene_assignment`, ...; local copy MD5
   `b75fd6dc29fac960df859f5b57689231`).

3. **GEP cohort matrices** (local processed Affymetrix matrices, not
   distributed here). Place them under `data/raw/gep/`, or point
   `TTLL12_GEP_HD_CSV` / `TTLL12_GEP_MM_CSV` (or `TTLL12_GEP_DIR`) to them:
   - `GEP.HD.MGUS.SMfullexpr.csv`: 78 samples (HD n = 22, MGUS n = 44,
     SMM n = 12), MD5 `78bee64deb30073303d0e14151b3a2e6`
   - `MM除去MY组fullexpr.csv`: 414 MM samples, MD5
     `d2636694508e44e5e681b07a55b4cc4e`
     (the MM group used for the boxplots is these 414 samples after excluding
     the 145-sample `MY` group; the excluded group is in the local file
     `data文件/MM.only.MY.csv` on the analysis disk)

## Curated (committed)

| File | Description |
|---|---|
| `data/curated/gep_ttll12_expression.tsv` | 492 GEP samples: `sample_id`, `group` (HD/MGUS/SMM/MM), `ttll12_intensity` (linear), `ttll12_log2` (`log2(intensity + 1)`) |
| `data/curated/aag_gene_set.tsv` | 3,284 amino-acid-related genes (AAGs), column `gene` |
| `data/curated/gse39754_deg_lfc2.tsv` | 402 GSE39754 DEGs from the original lfc2 set, with limma statistics |
| `data/curated/gse39754_aag_deg_overlap.tsv` | 65 DEGs overlapping AAGs, with limma statistics |
| `data/curated/gse24080_dataset1_mime1_input.tsv` | 559 GSE24080 Dataset1 samples: `ID`, `OS.time`, `OS`, 63 candidate genes |
| `data/curated/mime1_gse24080_candidate_genes.tsv` | 65 candidate genes with `in_gse24080_dataset1` flag |
| `data/curated/mime1_gse24080_feature_screen.tsv` | 156 method-gene rows from `res.feature.all` (18 methods, 9 genes) |
| `data/curated/mime1_gse24080_method_summary.tsv` | per-method selected gene counts and genes |
| `data/curated/mime1_gse24080_top9_genes.tsv` | top-9 genes and selection frequencies (18 or 16 methods) |
| `data/curated/survival_ttll12_gse136337_pfs.tsv` | GSE136337 PFS: sample, time, event, TTLL12 expression, group |
| `data/curated/survival_ttll12_gse24080_efs.tsv` | GSE24080 EFS: sample, time, event, TTLL12 expression, group |
| `data/curated/survival_ttll12_gse24080_os.tsv` | GSE24080 OS: sample, time, event, TTLL12 expression, group |
| `data/curated/survival_ttll12_gse136337_os.tsv` | GSE136337 OS: sample, time, event, TTLL12 expression, group |
| `data/curated/survival_ttll12_mmrf_os.tsv` | MMRF OS: sample, time, event, TTLL12 expression, group |
| `data/curated/gsva_ttll12_gse136337_selected_pathway_stats.tsv` | 17 selected pathways: group means/SE, High-Low difference, 95% CI, limma P/adj.P, stars |
| `data/curated/gsva_ttll12_gse136337_selected_pathway_scores.tsv` | GSVA scores for the 17 pathways across 426 samples with group |
| `data/curated/gsva_ttll12_gse136337_limma_full.tsv.gz` | Full limma table for all 16,213 GO terms |
| `data/curated/wgcna_mmrf_module_colors.tsv` | 16,511 genes with final WGCNA module label/color |
| `data/curated/wgcna_mmrf_module_eigengenes.tsv` | 859 samples x 63 ordered module eigengenes |
| `data/curated/wgcna_mmrf_traits.tsv` | 859 samples: raw/filled ISS stage and OS time (with original cli row order) |
| `data/curated/wgcna_mmrf_module_trait_stats.tsv` | Legacy positional and sample-aligned module-trait correlations/p |
| `data/curated/wgcna_mmrf_blue_gene_stats.tsv` | 725 blue genes: MM in blue, legacy/aligned GS for ISS and OS |
| `data/curated/wgcna_mmrf_go_enrichment_full.tsv` | Full enrichGO table for blue-module genes |
| `data/curated/wgcna_mmrf_go_enrichment_selected.tsv` | 15 GO terms plotted in the reference GO dot plot |
| `data/curated/wgcna_mmrf_network.rds` | Final 63-module WGCNA network object (curated intermediate) |
| `data/curated/wgcna_mmrf_tomplot_inputs.rds` | TOM plot inputs (700 selected genes, tree, colors) |
| `data/curated/ppi_ttll12_nodes.tsv` | 42-node TTLL12 PPI network nodes (BioGRID/IntAct/STRING union) |
| `data/curated/ppi_ttll12_edges.tsv` | 41 TTLL12 PPI edges |
| `data/curated/immune_baseline_pairs.tsv` | 326 baseline 1:1 GSE136337 CD138+ / GSE136324 WBM pairs with clinical metadata |
| `data/curated/immune_baseline_cibersort_scores.tsv` | 326 x 22 LM22 CIBERSORT proportions |
| `data/curated/immune_baseline_cibersort_stats.tsv` | CIBERSORT baseline Wilcoxon/BH stats |
| `data/curated/immune_baseline_cibersort_qc.tsv` | CIBERSORT correlation/RMSE/P per sample |
| `data/curated/immune_baseline_ssgsea29_scores.tsv` | 326 x 29 ssGSEA scores |
| `data/curated/immune_baseline_ssgsea29_stats.tsv` | ssGSEA baseline limma/BH stats |
| `data/curated/immune_baseline_marker28_scores.tsv` | Exploratory 28-cell marker mean z-scores |
| `data/curated/immune_baseline_marker28_stats.tsv` | Marker28 Wilcoxon/BH stats |
| `data/curated/immune_cohort_audit.tsv` | Old 794 vs corrected baseline 326 cohort counts |
| `data/curated/immune_old_all794_cibersort_stats.tsv` | Old all-794 CIBERSORT stats for comparison |
| `data/curated/immune_old_all794_ssgsea29_stats.tsv` | Old all-794 ssGSEA29 stats for comparison |
| `data/curated/wbm_samples.tsv` | All 867 GSE136324 WBM samples with metadata/outcomes/TTLL12 group |
| `data/curated/wbm_baseline_samples.tsv` | 354 baseline WBM samples |
| `data/curated/wbm_cohort_summary.tsv` | WBM cohort/timepoint/outcome counts |
| `data/curated/wbm_scores28_ssgsea_z.tsv` | 867 x 28 cell-type ssGSEA scores (baseline SD units) |
| `data/curated/wbm_scores28_meanz_z.tsv` | 867 x 28 marker mean-z scores |
| `data/curated/wbm_scores28_rankmean_z.tsv` | 867 x 28 marker rank-mean scores |
| `data/curated/wbm_scores29_ssgsea_z.tsv` | 867 x 29 immune signature ssGSEA scores |
| `data/curated/wbm_scores29_meanz_z.tsv` | 867 x 29 signature mean-z scores |
| `data/curated/wbm_cibersort_scores.tsv` | Old CIBERSORT LM22 result incl. QC columns |
| `data/curated/wbm_method_validation.tsv` | Per-feature correlation across scoring methods / old GSVA |
| `data/curated/wbm_cibersort_qc_summary.tsv` | CIBERSORT correlation/RMSE summary |
| `data/curated/wbm_cibersort_vs_marker.tsv` | Selected CIBERSORT-vs-marker concordance |
| `data/curated/wbm_type17_marker_expr_z.tsv` | 354 x 25 Type17 marker-gene z-scores for leave-one-out |
| `data/curated/wbm_program_scores_z.tsv` | 867 x 45 WBM MSigDB/niche program scores (baseline SD units) |
| `data/curated/cd138_programs_z.tsv` | 426 x 30 CD138+ GSVA/extra program scores + TTLL12 |
| `data/curated/wbm_mcpcounter_z.tsv` | 867 x 10 MCP-counter marker-mean scores |
| `data/curated/wbm_xcell_z.tsv` | 867 x 64 xCell-signature raw ssGSEA proxy scores |
| `data/curated/wbm_epic_z.tsv` | 867 x 7 EPIC-reference marker proxy scores |
| `data/curated/wbm_quantiseq_z.tsv` | 867 x 10 quanTIseq TIL10 signature proxy scores |
| `data/curated/wbm_program_pc_residual_z.tsv` | 354 baseline WBM programs residualized on PC score |
| `data/curated/wbm_tumor_subtracted_program_z.tsv` | 326 approximate pseudo-CD138- WBM program scores |
| `data/curated/wbm_tumor_subtracted_immune28_z.tsv` | 326 pseudo-CD138- 28-cell ssGSEA scores |
| `data/curated/wbm_tumor_subtracted_mcpcounter_z.tsv` | 326 pseudo-CD138- MCP-counter scores |
| `data/curated/wbm_extended_samples.tsv` | 867 WBM samples with baseline TTLL12 mapping/protocol/clinical fields |
| `data/curated/wbm_lr_corr.tsv` | WBM ligand–CD138+ receptor cross-compartment correlations |
| `data/curated/wbm_audit.tsv` | PFS-field and longitudinal PC-field audit |
| `data/curated/mcp_counter_genes.tsv` | MCP-counter official marker list |
| `data/curated/quantiseq_til10_signature.tsv` | quanTIseq TIL10 signature marker table |
| `data/curated/xcell_signatures.rds` | xCell 489 signature gene sets (64 cell types) |
| `data/curated/epic_signature_genes.rds` | EPIC-reference top-100 cell-type-specific marker sets |
| `results/tables/deep_falsify_pc_spline.tsv` | PC-spline partial correlations for 124 robust pairs |
| `results/tables/deep_falsify_pc_tertile.tsv` | PC-tertile-stratified correlations |
| `results/tables/deep_falsify_shared_genes.tsv` | Re-scoring after removing shared genes |
| `results/tables/deep_falsify_ttll12_module.tsv` | TTLL12 blue-module vs WBM-program correlations |
| `results/tables/deep_falsify_cd8_interaction.tsv` | CD8×TTLL12 interaction robustness rows |
| `results/tables/deep_falsify_granulocyte.tsv` | Granulocyte/eosinophil survival after PC spline+b2m |

The curated GEP table is derived data (multi-gene rows split, duplicate
symbols averaged, MM restricted to the 414-sample set after excluding the
145-sample MY group). Raw GEP full-expression matrices, the GSE39754 series
matrix, and the GPL5175 annotation file are not committed.

Venn inputs and provenance are documented in
`docs/methods_venn_deg_aag.md` (AAGs = 3,284 genes from the original
`fullgenelist.Rdata`; the 402 DEGs match the original lfc2 result).

Mime1 inputs and provenance are documented in
`docs/methods_mime1_gse24080.md`: the 9-gene figure uses **GSE24080
Dataset1 (559 samples)**, not GSE136337; the curated input contains the
63 candidate genes present in that matrix.

The GSE39754 heatmap uses the processed matrix
`data/processed/gse39754_symbol_log2.rds` and metadata
`gse39754_sample_metadata.tsv` generated by `scripts/01_prepare_gse39754.R`;
see `docs/methods_heatmap_gse39754_selected_genes.md`.

Survival raw inputs (not committed) are the local Rdata files
`data_OS_136337.Rdata`, `data_PFS_136337.Rdata`,
`data24080_survival.Rdata`, `data24080efs.Rdata`, `data_OS_mmrf.Rdata`
from the original `survival/` folder. Place them under `data/raw/survival/`
or set `TTLL12_SURVIVAL_DIR`; `scripts/11_prepare_survival_data.R` derives
the curated tables and optimal-cutpoint groups
(see `docs/methods_survival_ttll12.md`).

GSVA inputs: the original `GSVA/.RData` workspace (containing `gsva_es` and
`df_group`, not committed) is read via `TTLL12_GSVA_RDATA` by
`scripts/13_prepare_gsva_data.R`; `docs/methods_gsva_ttll12.md` describes
the original GSVA settings and the curated outputs.

WGCNA inputs are the local files in `WGCNA/` (`WGCNA_ready_data.RData`,
`MMRF_bluegenes.Rdata`, `ppi_network_advanced_nodes.txt`,
`ppi_network_advanced_edges.txt`), read via `TTLL12_WGCNA_DIR`; see
`docs/methods_wgcna_mmrf.md`. Curated WGCNA intermediates under
`data/curated/` allow the figures to be regenerated without the raw
859-sample expression matrix (which is not committed).

Immune inputs are the local files in `immune/` (`.RData` containing the old
CIBERSORT result, 29-signature ssGSEA matrix, 28-cell marker table,
GSE136324 ExpressionSet and GSE136337 phenotype), read via
`TTLL12_IMMUNE_DIR`; see `docs/methods_immune_baseline.md`. The old
CIBERSORT/ssGSEA matrices were generated on all 794 WBM samples and then
subset to the 326 baseline pairs; the original GSE136324 series matrix and
`.RData` are not committed.

Extended-direction inputs: `immune/.RData` (GSE136324 expression/annotation,
GSE136337 pData and classification), `survival/data_OS_136337.Rdata`
(GSE136337 expression and TTLL12), `GSVA/c2.all.v2025.1.Hs.symbols.gmt` and
`GSVA/c5.all.v2025.1.Hs.symbols.gmt`. Public signature resources (MCP-counter,
xCell, EPIC, quanTIseq) were downloaded from their GitHub repositories on
2026-12-23 and reduced to the curated signature tables above; these are
public gene lists, not patient-level raw data. xCell and EPIC/quanTIseq scores
in this analysis are signature-based proxies, not official constrained
deconvolution implementations.

## Generated (ignored by git)

| File | Description |
|---|---|
| `data/processed/gse39754_symbol_log2.rds` | gene symbol x sample matrix, `log2(normalized + 1)` |
| `data/processed/gse39754_sample_metadata.tsv` | sample ID, GEO accession, title, diagnosis, group |

Provenance check: the original plotting workbook
`data文件/GEP.HD.MGUS.SMM.MM.TTLL12.xlsx` (MD5
`7330b549bf371d5c3bad450abae0f0e8`) records HD 22 / MGUS 44 / SMM 12 /
MM (去除MY) 414 on its second sheet; its TTLL12 values after
`log2(x + 1)` match the `ttll12_log2` column of
`data/curated/gep_ttll12_expression.tsv` to `< 6e-8`.

Group labels (`CON` / `MM`) are parsed from the GEO `diagnosis:` field:
6 healthy donors (`CON`) and 170 newly diagnosed multiple myeloma (`MM`).
