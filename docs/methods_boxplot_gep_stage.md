# Methods — TTLL12 GEP disease-stage boxplot

## Data and the MM processing

The original plotting workbook on the analysis disk is
`data文件/GEP.HD.MGUS.SMM.MM.TTLL12.xlsx`:

- Sheet 1 contains linear TTLL12 intensities for 492 samples whose names are
  HD1-22, MGUS1-44, SMM1-12 and the GSM IDs of the MM samples.
- Sheet 2 records the group order/counts:
  `HD 22`, `MGUS 44`, `SMM 12`, `MM（去除MY）：414`.
- Its TTLL12 values match `expression/MY.CD1-2.HY.LB.MF-MS.PR.csv`
  (MD5 `2d0eb276eb6bc0305609542154294f6b`) to `< 3e-13`.

The MM group was therefore processed as follows: the **414-sample MM set
after excluding the 145-sample `MY` group** is used. The matrices are
`MM除去MY组fullexpr.csv` (414 MM samples) and the raw
`GEP.MM去MY.csv` (414 columns); the excluded 145 samples are stored in
`data文件/MM.only.MY.csv` (MY1-MY145). The combined per-sample TTLL12 vector
reconstructed by `scripts/04_prepare_gep.R` matches the original saved
`log2data_GEP_TTLL12only_ready2compare.Rdata` vector to `< 6e-8` on all
492 samples.

Caution: the file `expression/GEP.HD.MGUS.SMM.MM.TTLL12.csv` on the analysis
disk is a 559-column table with headers
MY/CDI/CDII/HY/LB/MF/MS/PR (145 + 28 + 60 + 116 + 58 + 37 + 68 + 47), not
the 492-sample HD/MGUS/SMM/MM table. It is not used for this figure.

## Values

- HD (n = 22) from `GEP.HD.MGUS.SMfullexpr.csv`
- MGUS (n = 44) and SMM (n = 12) from the same file
- MM (n = 414) from `MM除去MY组fullexpr.csv`
- gene symbols with ` /// ` are split; duplicate symbols are averaged
- expression shown is `log2(intensity + 1)` (no extra normalization)
- HD/MGUS/SMM group counts are verified against the original workbook.

## Statistics

Welch two-sample t-test against MM (R `t.test()`, unadjusted; matches the
original significance labels):

| Comparison | n | t | df | p | label |
|---|---|---|---|---|---|
| MM vs HD | 414 vs 22 | -3.51 | 23.98 | 1.79e-3 | ** |
| MM vs MGUS | 414 vs 44 | -3.52 | 53.98 | 8.78e-4 | *** |
| MM vs SMM | 414 vs 12 | -2.37 | 12.31 | 3.51e-2 | * |

Star cutpoints: `****` < 1e-4, `***` < 1e-3, `**` < 1e-2, `*` < 0.05, `ns`.

## Plot

`scripts/06_boxplot_gep_stage.R` draws the four-stage boxplot
(HD > MGUS > SMM > MM order) with the original palette
(`#2878B5`, `#9AC9DB`, `#F8AC8C`, `#C82423`), jittered grey points for all
samples, n labels, and three brackets comparing each group with MM.
Outputs: `results/figures/ttll12_boxplot_gep_stage.pdf` and `.png`
(300 dpi); statistics in `results/tables/ttll12_gep_stage_stats.tsv`.
