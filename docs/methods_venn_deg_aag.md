# Methods — DEGs and amino-acid-related genes (AAGs) Venn diagram

## Inputs

- **DEGs (402 genes)**: original GSE39754 result
  `expression/allDiff_pair39754_lfc2_0.05.Rdata`
  (MM vs CON limma, `|logFC| > 2` and `P < 0.05`; the 402 genes are
  identical to the current limma table filtered on `adj.P.Val < 0.05` and
  `|logFC| > 2`, setequal = TRUE). Curated copy:
  `data/curated/gse39754_deg_lfc2.tsv`.
- **AAGs (3,284 genes)**: original `expression/fullgenelist.Rdata` object
  `genefull` (3,284 unique gene symbols, including TTLL12); MD5
  `90a3b636589d7ea7d3615e58b4729d9e`. Curated copy:
  `data/curated/aag_gene_set.tsv`.
  - Note: the separate `genelist.Rdata` (42 genes: MYC, CTNNB1, JAG2,
    NOTCH1, ...) is **not** the AAG set; its overlap with the 402 DEGs is 0.
  - The 65-gene intersection is already saved separately in
    `machine_learning/genelist.Rdata` (MD5
    `ed16648f72c9841ff5af52974e46a6c7`); it is setequal to the computed
    intersection and includes TTLL12. Curated copy:
    `data/curated/gse39754_aag_deg_overlap.tsv`.

## Counts (matches the original figure)

| Region | n | % of union |
|---|---|---|
| DEGs only | 337 | 9.3% |
| DEGs & AAGs | 65 | 1.8% |
| AAGs only | 3219 | 88.9% |
| Union | 3621 | 100% |

Percentages are region count / union count x 100, rounded to 1 decimal.

## Plot

`scripts/07_venn_deg_aag.R` uses `ggvenn` with the original colors
(`#9BBBE1`, `#F09BA0`), `fill_alpha = 0.5`, no stroke, set names DEGs/AAGs,
counts plus percentages. Outputs:
`results/figures/venn_gse39754_deg_aag.pdf` and `.png` (300 dpi);
counts in `results/tables/venn_gse39754_deg_aag_counts.tsv`.
