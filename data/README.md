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

## Generated (ignored by git)

| File | Description |
|---|---|
| `data/processed/gse39754_symbol_log2.rds` | gene symbol x sample matrix, `log2(normalized + 1)` |
| `data/processed/gse39754_sample_metadata.tsv` | sample ID, GEO accession, title, diagnosis, group |

Group labels (`CON` / `MM`) are parsed from the GEO `diagnosis:` field:
6 healthy donors (`CON`) and 170 newly diagnosed multiple myeloma (`MM`).
