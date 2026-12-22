# Methods — full Astra-plan WBM microenvironment analysis (GSE136324 / GSE136337)

## Scope and data audit

- **GSE136324**: 867 whole-bone-marrow (WBM) samples, 436 patients, 8 time
  points; baseline `A_BeforeTreatment` = 354 unique patients (one sample per
  patient; 153 OS events, 190 PFS events).
- **GSE136337**: 426 baseline CD138+-selected plasma-cell samples. Baseline
  1:1 pairing by patient/date = 326 patients (Low 204 / High 122).
- Additional audit in this round (`data/curated/wbm_audit.tsv`):
  - `monthspfs` and `monthspfs.ar` differ in **2/867** samples (both 92→81
    months); primary survival analyses use `monthspfs`, and the two fields
    should be treated as a minor unresolved audit item.
  - `pre_sort_flow_plasmacellpercent` and `pc_combest` in post-treatment
    samples equal the patient's baseline value in **360/360** and **347/347**
    non-missing comparisons. They are propagated baseline values and are
    **not** true longitudinal measurements; longitudinal tumor-content
    analyses should use expression-based `pcscorebiopsy` or new measurements.
  - GSE136324 metadata `cluster` (CD-1/CD-2/HY/LB/MF/MS/PR) is TC molecular
    subtype, not an immune cluster.
- Main scopes: baseline 354 for cross-sectional immune/niche analyses; 326
  paired baseline for CD138+↔WBM coupling, TTLL12 grouping, deconvolution
  comparison, survival interaction and Type17/hematopoiesis analyses;
  longitudinal change models only where baseline TTLL12 and baseline WBM are
  both available.

## Direction 1 — CD138+ tumor programs ↔ WBM microenvironment coupling

Inputs:
- CD138+ programs: existing 17 GSVA selected pathways + 13 extra custom
  ssGSEA programs (amino-acid/glutamine/purine metabolism, cell cycle/DNA
  replication, plasma-cell differentiation, immunoglobulin production,
  ribosome/RNP/RNA/rRNA processing, heme/hemoglobin) + TTLL12 expression
  (`data/curated/cd138_programs_z.tsv`, n=426).
- WBM programs (`data/curated/wbm_program_scores_z.tsv`, n=867): 32 MSigDB
  C2/C5 programs (interferon, antigen presentation, cytotoxicity, myeloid,
  granulopoiesis, erythrocyte/megakaryocyte/hematopoietic lineage, ECM/
  adhesion, osteoclast/osteoblast, angiogenesis, hypoxia, cytokines,
  JAK/STAT, chemokine, interleukins, IL6 receptor interactions, purine/
  glutamine/amino-acid metabolism, glycolysis/OXPHOS, heme/hemoglobin,
  cell cycle/DNA replication) + 13 curated MM niche/hematopoiesis marker
  panels (NICHE_MSC, NICHE_INFLAMMATORY, NICHE_SURVIVAL,
  NICHE_ADHESION_ECM, NICHE_OSTEOBLAST, NICHE_OSTEOCLAST,
  NICHE_ENDOTHELIAL, NICHE_HYPOXIA, HEMATOPOIETIC_PAN, GRANULOPOIESIS,
  ERYTHROPOIESIS, MEGAKARYOCYTE, IRON_HEME).
- Scores use the custom weighted ECDF ssGSEA implementation (alpha=0.25)
  validated against the old GSVA ssGSEA matrix for 29 signatures (Pearson
  r = 0.999999–1.000; `data/curated/wbm_method_validation.tsv`), plus
  gene-wise mean-z and rank-mean cross-checks for the 28-cell panel.

Analyses on 326 paired baseline patients:
- Raw Spearman correlations (31 CD138+ features × 45 WBM programs = 1,395
  tests; BH FDR). Partial correlations adjusting for `pcscorebiopsy`, ISS,
  age, sex, site (residual rank correlation, n=324 complete). Permutation:
  1,000 permutations of the paired WBM rows; empirical p and BH.
- Results:
  - Raw FDR<0.05: **410/1,395** pairs; partial FDR<0.05: **131**;
    permutation FDR<0.05: **402**; all three: **124**.
  - Strongest robust coupling: CD138+ **amino-acid metabolism** ↔ WBM
    amino-acid metabolism (rho 0.569, partial 0.557, permutation p=0.001,
    FDR=0.0064); CD138+ **RNA processing / ribosome biogenesis / RNP
    biogenesis / rRNA processing** ↔ WBM **granulopoiesis / granulocyte
    differentiation / hematopoietic cell lineage / erythropoiesis** (negative
    rho ≈ -0.32 to -0.38; partial ≈ -0.20 to -0.26; permutation FDR<0.05).
    These are association signatures; shared gene content and plasma-cell
    composition can contribute, and partial adjustment attenuates them.
  - Neural network-like cross-talk is more prominent for tumor biosynthetic
    programs than for TTLL12 single-gene expression: TTLL12_z top WBM
    correlations are NICHE_INFLAMMATORY (rho=0.112, p=0.043, FDR=0.115) and
    NICHE_HYPOXIA (0.098, p=0.079); no TTLL12–WBM pair survives BH FDR.
  - CCA: first canonical correlation 0.806, permutation p=0.005; ridge
    regression: top in-sample R² ≈ 0.336 (WBM amino-acid metabolism), most
    other programs R² 0.15–0.22; λ=237 by 5-fold CV. Full tables:
    `deep_cross_compartment_corr.tsv`, `..._partial.tsv`, `..._perm.tsv`,
    `deep_cca.tsv`, `deep_ridge_*.tsv`.

## Direction 2 — orthogonal deconvolution and tumor subtraction

Methods compared on the 326 paired baseline samples:
- MCP-counter marker mean log2 expression (10 populations; official HUGO
  marker list, downloaded from GitHub MCPcounter).
- xCell-signature raw ssGSEA proxy (64 cell types; 489 signatures aggregated
  per cell type; no spillover/calibration transform).
- EPIC-reference marker proxy (7 cell types; top 100 cell-type-specific
  reference genes from TRef; constrained EPIC optimization not run).
- quanTIseq TIL10 signature ssGSEA proxy (10 cell types; signature genes).
- CIBERSORT LM22 existing result (22 cell types).
- 28-cell marker ssGSEA.
These are **signature proxies** for xCell/EPIC/quanTIseq, not official
implementations; MCP-counter uses the official marker list with mean log2
expression. Original references: MCP-counter
([Becht et al., Genome Biol 2016](https://doi.org/10.1186/s13059-016-1070-5)),
xCell ([Aran et al., Genome Biol 2017](https://doi.org/10.1186/s13059-017-1349-1)),
EPIC ([Racle et al., eLife 2017](https://doi.org/10.7554/eLife.26476)),
quanTIseq ([Finotello et al., Genome Med 2019](https://doi.org/10.1186/s13073-019-0638-6)),
CIBERSORT LM22 ([Newman et al., Nat Methods 2015](https://doi.org/10.1038/nmeth.3337)).
MSigDB C2/C5 gene sets ([Liberzon et al., Cell Syst 2015](https://doi.org/10.1016/j.cels.2015.12.004)).

Results:
- Cross-method concordance is modest and method-dependent. Median pairwise
  correlations across canonical cell types (Table
  `deep_deconv_method_summary.tsv`): CIBERSORT vs EPIC 0.075, vs marker28
  0.149, vs xCell 0.230, vs MCPcounter 0.334; MCPcounter vs xCell 0.733,
  EPIC vs MCPcounter 0.629, marker28 vs EPIC 0.565. Individual pairs can be
  high (neutrophil marker28/xCell rho=0.962; xCell/MCPcounter 0.928;
  fibroblast EPIC/MCPcounter 0.867), but not globally interchangeable.
- Deconvolution vs plasma-cell content: many features are strongly
  associated with `pcscorebiopsy`; e.g., CIBERSORT Plasma cells rho=0.55,
  CIB Neutrophils -0.68, marker28 Macrophage -0.72; see
  `deep_deconv_pc_corr.tsv`.
- Deconvolution vs TTLL12 continuous (326 paired): only EPIC CD4_Tcells
  reached BH FDR 0.041 (rho=0.152, p=0.0058; a proxy score); CIBERSORT NK
  activated rho=0.149 p=0.0072 (FDR 0.158); no consistent cross-method
  TTLL12 signal (`deep_deconv_ttll12.tsv`).
- Approximate Danziger-style tumor subtraction: pseudo-CD138- profiles were
  constructed for 326 pairs by `log2(WBM_linear - f * CD138+_linear)` with
  f = CIBERSORT Plasma-cell fraction. This is **not** the original
  MGSM27/DCQ/ADAPTS method (Danziger et al., PLOS Medicine 2020,
  [DOI: 10.1371/journal.pmed.1003323](https://doi.org/10.1371/journal.pmed.1003323)).
  Raw vs pseudo program scores remained highly correlated; pseudo-CD138-
  PC-score correlations were only modestly reduced (e.g., myeloid raw -0.56
  vs pseudo -0.54), while PC-residual scores remove the linear PC association
  by construction. Including pseudo marker28/MCPcounter scores did not
  produce FDR-significant TTLL12 associations (`deep_subtraction_*`).
  Conclusion: approximate subtraction does not materially uncover a TTLL12
  immune-effector difference; a faithful MGSM27/DCQ run requires the
  original ADAPTS signatures/algorithm and a qualified expression scale.

## Direction 3 — TTLL12 and post-treatment microenvironment recovery

- Paired baseline WBM + baseline TTLL12 patients: 326; post-baseline samples
  with baseline TTLL12: B 173, C 45, D 5, E 10, F 25, G 10, H 93 (after
  excluding samples without baseline WBM).
- Change-score models: for each post timepoint, Δscore = post − baseline
  ~ baseline TTLL12_z + baseline score + age + sex + ISS + site + protocol;
  BH within method × timepoint. Mixed-model sensitivity: `nlme::lme`
  score ~ TTLL12_z × timepoint + covariates + (1|patient) for WBM programs
  (A/B/C/F/H).
- Results: **no feature/timepoint reached BH-FDR<0.05** in change-score
  models (minimum FDR 0.060, Activated B cell at F, n=25, beta=1.36,
  p=0.00216; C timepoint top nominal n=45). LME interaction terms (180 rows)
  had **no FDR<0.05**; top nominal F timepoint: erythropoiesis beta=-0.642
  p=0.0030, hemoglobin metabolism -0.642 p=0.0031; C timepoint purine
  -0.555 p=0.0058. These are hypothesis-generating, limited by small C/F
  sample sizes.
- Overall treatment changes (not stratified by TTLL12) remain large and
  highly significant (see previous `wbm_longitudinal_A_to_B.tsv`), confirming
  baseline and post-treatment WBM are not interchangeable. Flow PC/pc_combest
  cannot be used longitudinally because they are baseline-propagated
  (`wbm_audit.tsv`).

## Direction 4 — MM niche / stromal programs and ligand-receptor coupling

- Niche/ECM/osteoblast/osteoclast/endothelial/hypoxia/hematopoiesis panels
  are included in the 45 WBM programs. TTLL12 single-gene cross-compartment
  correlations are weak (top NICHE_INFLAMMATORY rho=0.112; FDR 0.115).
  WBM niche scores have strong associations with tumor biosynthetic programs
  (see Direction 1) but not with TTLL12 after FDR.
- Curated ligand–receptor correlations in 326 paired baseline patients
  (`data/curated/wbm_lr_corr.tsv`): most are weak; no canonical positive
  WBM-ligand/CD138+-receptor pair is compelling (e.g., CXCL12–CXCR4 rho=0.081
  p=0.14; IL6–IL6ST rho=-0.137 p=0.013; TNFSF13B–TNFRSF17 rho=-0.155
  p=0.005). These do not support strong ligand-receptor co-expression and
  should not be interpreted as communication without protein/spatial data.
  The original study reported bulk WBM–CD138+ pairing and non-tumor signal
  removal (Danziger 2020); de Jong et al. reported an inflammatory stromal
  landscape in MM (Nat Immunol 2021,
  [DOI: 10.1038/s41590-021-00931-3](https://doi.org/10.1038/s41590-021-00931-3)).

## Direction 5 — TTLL12 × microenvironment survival interaction

- Baseline paired 326; models `Surv(OS/PFS) ~ TTLL12_z * score + ISS + age +
  sex + site`; 410 feature × endpoint interaction models (some methods
  unavailable/constant); LRT vs no-interaction model; BH within
  method × endpoint (`deep_interaction_cox.tsv`).
- Only **one** interaction survived BH-FDR<0.05: **MCPcounter CD8 T cells ×
  TTLL12 for PFS**: interaction HR 1.23 (95% CI 1.07–1.42), p=0.00316,
  FDR=0.0316, LRT p=0.0044 (FDR=0.044), n=324. Nominally coherent positive
  interactions for other CD8/T-cell measurements (marker28 activated CD8 HR
  1.21 p=0.014; xCell CD8+ Tcm HR 1.18 p=0.032; EPIC CD8 HR 1.16 p=0.046;
  MCPcounter cytotoxic lymphocytes HR 1.18 p=0.047), but these did not pass
  FDR. OS top nominal was xCell Neurons (p=0.0019, FDR=0.12), likely noise.
  This is exploratory and requires external validation; it is not evidence
  of a causal interaction.

## Direction 6 — Type17 marker-program decomposition

- Type17 marker score was re-examined on baseline 354 samples:
  - Gene-level PFS Cox: ANK1 HR 0.786 (FDR 0.015), CEACAM3 HR 0.776
    (FDR 0.015), ANKRD22 HR 0.814 (p=0.0071, FDR 0.059), IL17RA HR 0.834
    (p=0.016), etc (`deep_type17_gene_cox.tsv`). No single gene explains the
    entire score.
  - Subscores (mean-z): all25 HR 0.769 OS / 0.756 PFS; IL17 core 8 genes HR
    0.826/0.820 (p=0.022/0.0089); nonIL17 17 genes HR 0.781/0.762
    (p=0.0048/0.00065). An **alternative canonical Th17 11-gene signature**
    (RORC, RORB, IL17A/F, IL22, IL23R, CCR6, CCR4, BATF, AHR, STAT3) gave
    HR 0.985 OS (p=0.86) and 0.922 PFS (p=0.29): **no replication of the
    prognostic effect by a canonical Th17 signature**.
  - The original Type17 score correlates strongly with WBM hematopoietic
    programs: granulopoiesis/granulocyte differentiation rho≈0.50–0.63,
    erythropoiesis 0.52, hemoglobin 0.52, iron/heme 0.55, and xCell
    Basophils 0.687 / Eosinophils 0.729; gene–program correlations show
    IL17RA with myeloid immunity rho=0.83. It likely captures a
    **hematopoietic/ myeloid-rich marrow program**, not Th17 cell abundance.
  - Adjusted for composite myeloid/heme programs, the Type17 score remains
    associated with OS/PFS (HR 0.744/0.783; `deep_type17_adjusted.tsv`), but
    interpretation as Th17 biology is not supported. The label should be
    revised to a **Type17-named hematopoietic/myeloid marker program**.

## Direction 7 — normal hematopoiesis / biosynthetic competition

- Cross-compartment (Table `deep_hematopoiesis_cross.tsv`):
  CD138+ RNA-processing/ribosome/RNP/DNA-replication programs correlate
  negatively with WBM granulopoiesis/erythropoiesis/hematopoietic lineage
  (rho -0.32 to -0.38; partial -0.20 to -0.26), while CD138+ amino-acid
  metabolism correlates positively with WBM amino-acid metabolism (rho 0.57);
  this may reflect shared gene modules/plasma-cell content and is not proof
  of nutrient competition.
- New univariate survival screen (`deep_survival_new_scores.tsv`): 38
  FDR<0.05 associations among new WBM/deconvolution scores. Most consistent
  and reproduced with multiple methods:
  - WBM **granulopoiesis**: PFS HR 0.766 (FDR 0.00194), OS HR 0.780
    (FDR 0.0196); adjusted for PC score/ISS/age/sex/site PFS HR 0.805
    (p=0.0034), OS HR 0.762 (p=0.00043).
  - xCell **Eosinophils**: PFS HR 0.710 (FDR 0.00043); adjusted PFS HR 0.704
    (p=0.00017), OS HR 0.676 (p=0.00011).
  - xCell **Neutrophils** PFS HR 0.763 (FDR 0.0064); adjusted PFS HR 0.763
    (p=0.0090). MCPcounter Neutrophils PFS HR 0.799 (p=0.005, adjusted
    p=0.051). These converge with the Danziger et al. granulocytic favorable
    TME result (PLOS Medicine 2020).
  - WBM **hematopoietic stem-cell differentiation** is adverse: PFS HR 1.336
    (FDR 0.0098), adjusted HR 1.319 (p=0.0035); OS adjusted HR 1.441
    (p=0.00059).
  - WBM **type I interferon response** PFS HR 1.266 (FDR 0.016); adjusted PFS
    p=0.095, adjusted OS HR 1.322 (p=0.0087).
  - Clinical lab correlations: b2m is strongly negatively correlated with
    erythropoiesis/granulopoiesis/megakaryocyte programs (rho -0.35 to
    -0.47); albumin positively with erythropoiesis (rho 0.14); LDH positively
    with purine metabolism (rho 0.15; `deep_hematopoiesis_lab_corr.tsv`).
    HGB/PLT are not available in GSE136324 metadata, so CBC validation is
    missing.
- These survival results are observational, internally cross-method
  consistent for granulocyte/eosinophil features, but not externally
  validated and may partly reflect residual tumor/plasma-cell burden.

## Cross-validation and limitations

- Internal validation used: old-GSVA vs custom ssGSEA (r≈1), ssGSEA vs mean-z
  vs rank-mean, CIBERSORT vs marker panels, raw vs partial vs permutation,
  ridge/CCA, multiple WBM programs vs xCell/MCPcounter proxies, univariate
  vs adjusted survival, and change-score vs LME longitudinal models.
- Not performed/limitations: no independent WBM cohort; no flow-cytometry/CBC
  data for most cell types; xCell/EPIC/quanTIseq are signature proxies, not
  official constrained deconvolution; approximate tumor subtraction is not
  MGSM27/ADAPTS/DCQ; MCPcounter/xCell gene list versions differ; shared
  MSigDB genes between CD138+ and WBM programs can inflate cross-compartment
  correlations; multiple-testing burden; survival associations are not causal;
  PFS has a 2-sample field audit discrepancy; `pcflow`/`pc_combest` are
  baseline-propagated in post samples.
- Manuscript-level reliability: **(a)** baseline paired sample selection and
  technical confounding (high confidence); **(b)** granulopoiesis/eosinophil/
  neutrophil favorable PFS association with adjustment and cross-method
  consistency (moderate confidence, internally validated, not external);
  **(c)** TTLL12 High/Low immune difference is null across methods (moderate-
  high confidence for these data); **(d)** cross-compartment tumor biosynthetic
  ↔ WBM granulopoiesis coupling (moderate, exploratory); **(e)** TTLL12 ×
  CD8 T-cell PFS interaction (low-moderate, exploratory); **(f)** Type17 score
  is not Th17-specific and instead tracks a hematopoietic/myeloid program
  (moderate-high, multiple lines).

## Files

Scripts: `26_build_mm_deep_features.R`,
`27_cross_compartment_and_niche.R`,
`28_deconvolution_tumor_subtraction.R`,
`29_longitudinal_recovery.R`,
`30_survival_interaction_type17_hematopoiesis.R`,
`31_adjusted_survival.R`, `32_plot_deep_results.R`.

Curated inputs/outputs: `cd138_programs_z.tsv`, `wbm_program_scores_z.tsv`,
`wbm_mcpcounter_z.tsv`, `wbm_xcell_z.tsv`, `wbm_epic_z.tsv`,
`wbm_quantiseq_z.tsv`, `wbm_program_pc_residual_z.tsv`,
`wbm_tumor_subtracted_program_z.tsv`,
`wbm_tumor_subtracted_immune28_z.tsv`,
`wbm_tumor_subtracted_mcpcounter_z.tsv`, `wbm_extended_samples.tsv`,
`wbm_lr_corr.tsv`, `wbm_audit.tsv`; signature resources
`mcp_counter_genes.tsv`, `quantiseq_til10_signature.tsv`,
`xcell_signatures.rds`, `epic_signature_genes.rds`.

Result tables: all `results/tables/deep_*.tsv`; figures: all
`results/figures/deep_*.png/pdf`.
