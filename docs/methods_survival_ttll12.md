# Methods — TTLL12 survival curves

## Grouping (optimal cutpoint)

The original code used `survminer::surv_cutpoint()`, which is a wrapper
around `maxstat::maxstat.test()` with `smethod = "LogRank"`,
`pmethod = "none"`, `minprop = 0.1`, `maxprop = 0.9`. This is reimplemented
in `scripts/11_prepare_survival_data.R`:

```r
maxstat.test(Surv(time, event) ~ ttll12_expr, data = d,
             smethod = "LogRank", pmethod = "none",
             minprop = 0.1, maxprop = 0.9)
```

`Low` = expression <= cutpoint, `High` = expression > cutpoint. Group
counts include all samples in the source data frame (before survival fit
drops missing time/event, e.g. one MMRF row).

## Datasets and endpoints

| Panel | Source object (survival/) | Time | Event | n | cutpoint | Low / High |
|---|---|---|---|---|---|---|
| GSE136337 PFS | `data_PFS_136337` | `OS.time` (PFS time) | `OS` (PFS event) | 426 | 3.12881 | 383 / 43 |
| GSE24080 EFS | `data24080_forest` | `EFS.days.` | `EFS.censor` | 408 | 10.29326 | 367 / 41 |
| GSE24080 OS | `data24080_survival` | `OS.time` | `OS` | 408 | 10.07974 | 330 / 78 |
| GSE136337 OS | `data_OS_136337` | `OS.time` | `OS` | 426 | 3.04851 | 267 / 159 |
| MMRF OS | `data_OS_mmrf` | `OS.time` | `OS` | 764 (763 complete) | 2.83871 | 283 / 481 |

Note: the GSE136337 PFS object keeps column names `OS.time`/`OS`, which hold
the PFS time/event (as in the original code). The GSE136337 OS/PFS cutpoints
differ because the endpoint differs.

## Results (log-rank p; Cox HR High vs Low)

| Panel | log-rank p | HR (95% CI) |
|---|---|---|
| GSE136337 PFS | 0.0040 | 1.93 (1.22-3.05) |
| GSE24080 EFS | 8.77e-5 | 2.43 (1.54-3.85) |
| GSE24080 OS | 0.00145 | 1.82 (1.25-2.64) |
| GSE136337 OS | 0.00274 | 1.55 (1.16-2.08) |
| MMRF OS | 0.00563 | 1.64 (1.15-2.34) |

All five reproduce the reference figure group counts, p-values and HRs.
`results/tables/survival_ttll12_summary.tsv` contains fuller statistics
(cutpoints, medians, event counts, time ranges).

## Plot

`scripts/12_plot_survival_curves.R` draws five **individual** Kaplan-Meier
figures (no composite layout, per request) with step curves, censor marks,
legend labels `Low (n = ...)` / `High (n = ...)`, title
`TTLL12 Expression in <cohort>`, and the log-rank p + HR annotation.
Colors: Low `#14517C`, High `#D8383A` (same palette as original code).
Outputs: `results/figures/survival_ttll12_<cohort>_<endpoint>.{pdf,png}`.

The raw full-expression survival Rdata files are local and not committed;
curated per-sample tables (`sample_id`, `time`, `event`, `ttll12_expr`,
`group`) are committed under `data/curated/survival_ttll12_*.tsv`.
