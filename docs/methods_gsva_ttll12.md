# Methods — GSVA for TTLL12 High vs Low (GSE136337)

## Analysis in the original code (`GSVA/GSVA.R`)

- Cohort: `GSVAdata_136337` (426 samples x 17,482 columns: ID, OS.time, OS
  plus gene expression). Groups are the optimal-cutpoint TTLL12 groups for
  GSE136337 OS from `survminer::surv_cutpoint()` (maxstat log-rank):
  cutpoint 3.0485, Low = 267, High = 159. This matches
  `data/curated/survival_ttll12_gse136337_os.tsv` exactly (sample order and
  labels).
- Gene sets: MSigDB `c5.all.v2025.1.Hs.symbols.gmt` (GO) parsed with
  `GSEABase::getGmt()`; GSVA was run with
  `GSVA::gsva(gsvaParam(gene_set, go_list, maxDiff = TRUE))`, producing a
  16,213 GO-term x 426-sample score matrix.
- Differential GSVA scores: limma design `~ TTLL12_group` with Low as
  reference; `lmFit` -> `eBayes`; `topTable(adjust = "BH",
  coef = "group_listHigh", number = Inf)`. The original script filtered
  `p.value = 0.0005` (raw P) for plotting; the curated full table keeps all
  16,213 terms.

The GSVA package was not installed in the reconstruction environment, so the
GSVA scores were imported from the original saved workspace
(`GSVA/.RData`); limma was re-run from those scores and reproduces the saved
topTable (max |Delta logFC| = 2.1e-15, max |Delta adj.P| = 1.6e-15).

## Selected pathways (reference figure)

17 terms in 6 modules (GO IDs and display labels/categories are stored in
`data/curated/gsva_ttll12_gse136337_selected_pathway_stats.tsv`):

| Module | Pathways (display labels) |
|---|---|
| 合成端 · 核糖体生成 | RNA Pol I Complex; 90S Preribosome; rRNA Transcription; 40S Biogenesis |
| 合成端 · 核苷酸从头合成 | De Novo IMP Synthesis; De Novo AMP Synthesis |
| 折叠端 · 折叠 / 伴侣 | CCT / TriC Chaperonin; ER Protein Folding |
| 质控端 · UPR-ERAD | Unfolded Protein Response; ER Stress Response; ERAD Pathway; IRE1-Mediated UPR |
| 质控端 · 自噬 | Autophagosome Organization; Autophagosome Maturation |
| 加工端 · Cajal 体 RNP 定位 | Telomerase RNA Localization; scaRNA Localization; Protein Localization |

All 17 pathways have limma BH-adjusted P < 0.001 (stars `***`; max adj.P =
3.56e-4).

## Figure definition (local PPT-style redraw)

`scripts/14_plot_gsva_pathway_barplot.R`:

- bar = mean(GSVA score High) - mean(GSVA score Low) for each pathway;
  this equals the limma logFC (verified to < 2e-15)
- error bars = 95% CI of the mean difference:
  diff +/- 1.96 * sqrt(SE_high^2 + SE_low^2),
  where SE = SD / sqrt(n) within each group (n = 267 Low, 159 High)
- positive red `#B82A3C`, negative blue `#3372B1`; grey error bars; black `***`
- values and statistics:
  `data/curated/gsva_ttll12_gse136337_selected_pathway_stats.tsv`
- scores (426 samples x 17 pathways, with group):
  `data/curated/gsva_ttll12_gse136337_selected_pathway_scores.tsv`
- full limma table (16,213 terms):
  `data/curated/gsva_ttll12_gse136337_limma_full.tsv.gz`

Direction summary: ribosome biogenesis, de novo IMP/AMP synthesis,
CCT/TriC chaperonin and Cajal-body RNP localization are higher in TTLL12-High;
ER protein folding, UPR-ERAD components and autophagy are lower in
TTLL12-High. These are association results from GSVA scores, not causal
effects.
