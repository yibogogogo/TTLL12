# Data

Raw public-dataset files and intermediate matrices are **not** committed to
this repository. Curated derived tables under `data/curated/` are committed
(see below).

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

## Curated (committed)

| File | Description |
|---|---|
| `data/curated/gep_ttll12_expression.tsv` | 492 GEP samples: `sample_id`, `group` (HD/MGUS/SMM/MM), `ttll12_intensity` (linear), `ttll12_log2` (`log2(intensity + 1)`) |
| `data/curated/aag_gene_set.tsv` | 3,284 amino-acid-related genes (AAGs), column `gene` |
| `data/curated/gse39754_deg_lfc2.tsv` | 402 GSE39754 DEGs from the original lfc2 set, with limma statistics |
| `data/curated/gse39754_aag_deg_overlap.tsv` | 65 DEGs overlapping AAGs, with limma statistics |
| `data/curated/gse24080_dataset1_mime1_input.tsv` | 559 GSE24080 Dataset1 samples: `ID`, `OS.time`, `OS`, 63 candidate genes |
| `data/curated/mime1_gse24080_candidate_genes.tsv` | 65 candidate genes with `in_gse24080_dataset1` flag |
| `data/curated/mime1_gse24080_feature_screen.tsv` | 156 method-gene rows from `res.feature.all` (18 methods, 9 genes) |
| `data/curated/mime1_gse24080_method_summary.tsv` | per-method selected gene counts and genes |
| `data/curated/mime1_gse24080_top9_genes.tsv` | top-9 genes and selection frequencies (18 or 16 methods) |

The curated GEP table is derived data (multi-gene rows split, duplicate
symbols averaged, MM restricted to the 414-sample set after excluding the
145-sample MY group). Raw GEP full-expression matrices, the GSE39754 series
matrix, and the GPL5175 annotation file are not committed.

Venn inputs and provenance are documented in
`docs/methods_venn_deg_aag.md` (AAGs = 3,284 genes from the original
`fullgenelist.Rdata`; the 402 DEGs match the original lfc2 result).

Mime1 inputs and provenance are documented in
`docs/methods_mime1_gse24080.md`: the 9-gene figure uses **GSE24080
Dataset1 (559 samples)**, not GSE136337; the curated input contains the
63 candidate genes present in that matrix.

## Generated (ignored by git)

| File | Description |
|---|---|
| `data/processed/gse39754_symbol_log2.rds` | gene symbol x sample matrix, `log2(normalized + 1)` |
| `data/processed/gse39754_sample_metadata.tsv` | sample ID, GEO accession, title, diagnosis, group |

Provenance check: the original plotting workbook
`data文件/GEP.HD.MGUS.SMM.MM.TTLL12.xlsx` (MD5
`7330b549bf371d5c3bad450abae0f0e8`) records HD 22 / MGUS 44 / SMM 12 /
MM (去除MY) 414 on its second sheet; its TTLL12 values after
`log2(x + 1)` match the `ttll12_log2` column of
`data/curated/gep_ttll12_expression.tsv` to `< 6e-8`.

Group labels (`CON` / `MM`) are parsed from the GEO `diagnosis:` field:
6 healthy donors (`CON`) and 170 newly diagnosed multiple myeloma (`MM`).
