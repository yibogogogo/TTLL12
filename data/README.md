# Data

Raw and intermediate data are **not** committed to this repository.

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

## Generated (ignored by git)

| File | Description |
|---|---|
| `data/processed/gse39754_symbol_log2.rds` | gene symbol x sample matrix, `log2(normalized + 1)` |
| `data/processed/gse39754_sample_metadata.tsv` | sample ID, GEO accession, title, diagnosis, group |
| `data/processed/gep_ttll12_log2.tsv` | GEP TTLL12 `log2(intensity + 1)`, sample ID, group |

Provenance check: the original plotting workbook
`data文件/GEP.HD.MGUS.SMM.MM.TTLL12.xlsx` (MD5
`7330b549bf371d5c3bad450abae0f0e8`) records HD 22 / MGUS 44 / SMM 12 /
MM (去除MY) 414 on its second sheet; its TTLL12 values after
`log2(x + 1)` match the `gep_ttll12_log2.tsv` expression column to `< 6e-8`.

Group labels (`CON` / `MM`) are parsed from the GEO `diagnosis:` field:
6 healthy donors (`CON`) and 170 newly diagnosed multiple myeloma (`MM`).
