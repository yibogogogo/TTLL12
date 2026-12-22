# Methods — Mime1 feature screening (GSE24080 Dataset1)

## Dataset and provenance

- **Cohort used for the 9-gene Mime1 figure: GSE24080 (Dataset1, 559 samples
  × 22,883 genes)**. In the original analysis workspace
  (`machine_learning/.RData`), `list_train_vali_Data` was loaded from
  `prognostic scanning 3.0/finalmodel.Rdata` and contains:
  - `Dataset1`: 559 × 22,883; IDs `P0002-01-FAKE03-U133Plus-2` etc.
    (408 IDs overlap `GSE24080_survival`, 0 overlap with GSE136337)
  - `Dataset2`: 424 × 17,482 (GSE136337-like)
  - `Dataset3`: 859 × 60,663 (MMRF-like)
- The saved `res.feature.all` result in `.RData` exactly matches the
  provided figure: 18 methods, 9 genes, 6 genes selected by all 18 methods
  and 3 genes by 16 methods. `.Rhistory` shows `res.feature.all` was
  produced by `ML.Corefeature.Prog.Screen(InputMatrix = list_train_vali_Data$Dataset1,
  candidate_genes = genelist, mode = "all", nodesize = 5, seed = 5201314)`.
- The separate `complete_model.Rdata` list contains five cohorts
  (`GSE136337_survival`, `MMRF_survival`, `GSE136337_PFS`,
  `GSE24080_survival`, `GSE24080_EFS`). Its `GSE136337_survival` screen
  (`res.GSE136337_survival`) selects only 4 genes
  (NAT14, TTLL12, NDUFA13, PPA1) and does **not** match this figure.
  GSE136337 is therefore not the data behind the 9-gene figure.

## Candidate genes

`genelist <- intersect(rownames(allDiff_pair39754), genefull)` = the 65
GSE39754 DEG ∩ AAG genes (same as the 65-gene Venn overlap; includes TTLL12).
63 of the 65 are present in Dataset1; `BIRC8` and `USP17L6P` are absent from
Dataset1. Mime1 internally intersects `candidate_genes` with the expression
matrix columns.

Curated input:
`data/curated/gse24080_dataset1_mime1_input.tsv` (559 samples; columns
`ID, OS.time, OS` + 63 candidate genes; OS.time 30-8070 days; OS 0/1 =
387/172). Candidate presence flags:
`data/curated/mime1_gse24080_candidate_genes.tsv`.

## Mime1 call and result

Package: `Mime1` (GitHub `l-magnificence/Mime`, version 0.0.0.9000; associated
paper: *Mime: A flexible machine-learning framework to construct and visualize
models for clinical characteristics prediction and feature selection*,
Comput Struct Biotechnol J 2024, DOI 10.1016/j.csbj.2024.06.035).
The package was not installed in the reconstruction environment; the result
was imported from the original saved workspace object `res.feature.all`.

Call used:

```r
res.feature.all <- ML.Corefeature.Prog.Screen(
  InputMatrix = list_train_vali_Data$Dataset1,
  candidate_genes = genelist,
  mode = "all", nodesize = 5, seed = 5201314
)
```

Original plotting calls:

```r
core_feature_select(res.feature.all)          # UpSet plot
core_feature_rank(res.feature.all, top = 9)   # top-9 frequency dot plot
```

Results (18 methods; 156 method-gene rows; 9 unique genes; figure bars 6/3):

- Selected by all 18 methods (n = 6): **KLHL20, NOD2, PIAS3, SH3BP2,
  SLC24A3, TTLL12** (frequency 18).
- Selected by 16 methods (n = 3, not selected by StepCox+both and
  StepCox+backward): **BIRC3, PPA1, SUMO1** (frequency 16).
- 18 methods: Lasso; Enet[α=0.1–0.9] (9); SVM-REF; Boruta; Xgboost; RSF;
  CoxBoost; StepCox+both; StepCox+backward; StepCox+forward.

Curated result files:
`data/curated/mime1_gse24080_feature_screen.tsv` (method, selected_gene),
`data/curated/mime1_gse24080_method_summary.tsv` (per-method counts/genes),
`data/curated/mime1_gse24080_top9_genes.tsv` (frequency table).

## Reproduction scripts

- `scripts/08_mime1_gse24080_screen.R`: optional re-run of the Mime1 screen
  (requires Mime1 + its ML dependencies; not run here). Writes
  `results/tables/mime1_gse24080_feature_screen_rerun.tsv` and compares
  method-gene pairs with the curated result.
- `scripts/09_plot_mime1_gse24080.R`: reproduces the combined figure from
  the curated result table using UpSetR + ggplot2 + DOSE + patchwork:
  outputs `results/figures/mime1_gse24080_feature_selection.pdf` and `.png`
  and pattern/gene-frequency tables in `results/tables/`.
