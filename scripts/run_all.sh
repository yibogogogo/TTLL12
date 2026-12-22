#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [ -d "${ROOT}/.Rlib" ]; then
  export R_LIBS_USER="${ROOT}/.Rlib${R_LIBS_USER:+:${R_LIBS_USER}}"
fi
Rscript "${ROOT}/scripts/01_prepare_gse39754.R" "${ROOT}"
Rscript "${ROOT}/scripts/02_diff_limma_gse39754.R" "${ROOT}"
Rscript "${ROOT}/scripts/03_volcano_gse39754.R" "${ROOT}"
Rscript "${ROOT}/scripts/04_prepare_gep.R" "${ROOT}"
Rscript "${ROOT}/scripts/05_boxplot_ttll12_gse39754_gep.R" "${ROOT}"
Rscript "${ROOT}/scripts/06_boxplot_gep_stage.R" "${ROOT}"
Rscript "${ROOT}/scripts/07_venn_deg_aag.R" "${ROOT}"
Rscript "${ROOT}/scripts/09_plot_mime1_gse24080.R" "${ROOT}"
Rscript "${ROOT}/scripts/10_heatmap_gse39754_selected_genes.R" "${ROOT}"
Rscript "${ROOT}/scripts/11_prepare_survival_data.R" "${ROOT}"
Rscript "${ROOT}/scripts/12_plot_survival_curves.R" "${ROOT}"
Rscript "${ROOT}/scripts/13_prepare_gsva_data.R" "${ROOT}"
Rscript "${ROOT}/scripts/14_plot_gsva_pathway_barplot.R" "${ROOT}"
