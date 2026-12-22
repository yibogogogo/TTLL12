# Methods — GSE39754 heatmap of the 9 selected genes

## Data and settings

- Expression matrix: `data/processed/gse39754_symbol_log2.rds` (17,804 genes
  x 176 samples; `normalizeBetweenArrays()` followed by `log2(x + 1)` from
  `scripts/01_prepare_gse39754.R`).
- Samples: GSE39754, 6 healthy donors (CON) and 170 newly diagnosed MM (MM);
  sample order follows the GEO series matrix (CON first, then MM).
- Genes and display order (same as the original `expression/Heatmap.R`
  `geneinterested` vector, i.e. the 9 Mime1-selected genes):
  TTLL12, SLC24A3, SH3BP2, PIAS3, NOD2, KLHL20, SUMO1, PPA1, BIRC3.
- pheatmap settings (same as original):
  `scale = "row"` (row z-score), `cluster_rows = FALSE`,
  `cluster_cols = FALSE`, `show_colnames = FALSE`, `border_color = NA`,
  `color = colorRampPalette(c("blue", "white", "red"))(100)`.
- Column annotation: `Group` with `CON = #2878B5`, `MM = #C82423`.

## Value checks

- All 9 genes are present in the GSE39754 symbol matrix.
- Row z-score range across the 9 x 176 matrix: -7.39 to 6.05; the color key
  displays ticks -6 to 6. The strong negative z-scores in CON samples reflect
  the small healthy-donor group relative to MM.

## Reproduction

`scripts/10_heatmap_gse39754_selected_genes.R` produces:
`results/figures/gse39754_selected_genes_heatmap.pdf` and `.png`
(300 dpi; dimensions 10.96 x 2.32 in).
