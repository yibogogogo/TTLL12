# Methods — MMRF-COMPASS WGCNA and related figures

## Data and network reconstruction

- Expression matrix: `WGCNA/WGCNA_ready_data.RData` -> `datExpr`
  (859 samples x 16,511 genes) and `cli` (859 x 3: barcode,
  `iss_stage_numeric`, `OS.time`). `cli` row order differs from
  `datExpr` row order (same 859 sample IDs).
- Network: `WGCNA::blockwiseModules(datExpr, power = 4,
  TOMType = "unsigned", minModuleSize = 30, mergeCutHeight = 0.2,
  deepSplit = 3, numericLabels = TRUE, pamRespectsDendro = FALSE)`.
  Re-running this from `WGCNA_ready_data.RData` reproduces exactly:
  - **63 modules** (including grey), 16,511 genes;
  - blue module = 725 genes, identical to saved `MMRF_bluegenes.Rdata`;
  - TTLL12 is in the blue module;
  - `moduleEigengenes()` + `orderMEs()` row order matches the reference
    module-trait heatmap exactly.
- The saved `MMRF-networkConstruction-auto.RData` contains a stale
  36-module network (blue = 1,290 genes) and is not the final network.
  The local `WGCNA/.RData` and `.RDataTmp` copies are truncated (gzip
  unexpected EOF) and cannot be loaded; the final network was rebuilt from
  `WGCNA_ready_data.RData` with the parameters above and verified against
  `MMRF_bluegenes.Rdata`.
- **Sample-count discrepancy**: the reference TOM figure annotation says
  `MMRF-COMPASS 队列 n=764`, but the WGCNA expression matrix actually has
  **859** samples; 764 (763 after merging with expression) is the MMRF
  survival/clinical subset used elsewhere. The TOM figure should be labelled
  with 859 WGCNA samples unless the WGCNA is rerun on the 763-sample subset.

## Legacy trait-order issue (important)

In the original code, `cli` rows were paired **positionally** with
`datExpr` rows even though their row orders differ. This affects the
reference module-trait heatmap and the two MM-vs-GS scatter plots. Both the
legacy (position-reproducing) and sample-ID-aligned corrected versions are
provided:

| Quantity | Legacy (reference) | Sample-aligned (corrected) |
|---|---|---|
| MEblue vs ISS (Spearman r, p) | 0.016, 0.63 | 0.224, 3.4e-11 |
| MEblue vs OS time (Spearman r, p) | -0.061, 0.075 | 0.126, 2.1e-4 |
| MM-GS cor (Iss Stage) | -0.138, p = 2.0e-4 | 0.454, p = 3.4e-38 |
| MM-GS cor (OS time) | 0.194, p = 1.4e-7 | 0.525, p = 1.2e-52 |
| TTLL12 GS (Iss / OS) | 0.0418 / 0.0843 | 0.1755 / 0.1556 |

The missing ISS values (21 samples) were median-filled before computing
traits, as in the original code. The corrected results should be used for
biological interpretation; the legacy figures reproduce the reference images.
The reference scatter labels (`cor=-0.14, p=0.00016`; `cor=0.19, p=2.5e-7`)
match the legacy positional pairing closely; the slight differences are from
version/rounding details.

## Files and figure definitions

- Node/edge PPI network: `ppi_network_advanced_nodes.txt` (42 nodes:
  TTLL12 + 41 interactors) and `ppi_network_advanced_edges.txt` (41 edges)
  from the BioGRID + IntAct + STRING union; all node names match the
  reference network. Curated copies: `data/curated/ppi_ttll12_nodes.tsv`,
  `data/curated/ppi_ttll12_edges.tsv`.
- TOM heatmap: `set.seed(10)`, select 700 of 16,511 genes, power 4,
  `plotDiss = selectTOM^7`, `TOMplot` with
  `colorpanel(250, "red", "orange", "lemonchiffon")`; inputs saved in
  `data/curated/wgcna_mmrf_tomplot_inputs.rds` (700x700 `plotDiss`,
  hclust tree, colors, selected genes).
- Module-trait heatmap: 63 modules x 2 traits (Iss.Stage, OS.time),
  Spearman correlation, white-red-blue `#2166AC`/white/`#B2182B`, curved
  text = r (p); legacy and corrected versions.
- MM-vs-GS scatter: 725 blue-module genes, x = |MM in blue|, y = |GS|,
  blue open circles, TTLL12 red point and label; legacy and corrected.
- GO enrichment: `clusterProfiler::enrichGO(gene = blue_module_genes,
  keyType = "SYMBOL", OrgDb = org.Hs.eg.db, ont = "ALL", pAdjustMethod =
  "BH")`; 15 selected terms (5 BP, 5 CC, 5 MF) from the full table;
  `mitochondrial protein-containing complex` is included as in the reference
  even though its BH-adjusted P is 0.107. Full table:
  `data/curated/wgcna_mmrf_go_enrichment_full.tsv`; selected:
  `wgcna_mmrf_go_enrichment_selected.tsv`.

## Scripts and outputs

- `15_prepare_wgcna_mmrf.R`: curated data preparation
- `16_plot_wgcna_mmrf_tom.R`: TOM heatmap
- `17_plot_wgcna_mmrf_scatter.R`: 2 traits x legacy/corrected = 4 scatter files
- `18_plot_wgcna_mmrf_module_trait.R`: legacy + corrected heatmaps
- `19_plot_wgcna_mmrf_go.R`: GO dot plot
- `20_plot_wgcna_mmrf_ppi_network.R`: PPI network

All figures are also written to `results/figures/` as PDF and 300-dpi PNG.
