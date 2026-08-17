#!/usr/bin/env bash
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONFIG="${1:-${PROJECT_DIR}/config/pipeline.yaml}"
SCRIPTS="${PROJECT_DIR}/scripts"
RESULTS="${PROJECT_DIR}/results"

run() {
  echo "[$(date -u '+%Y-%m-%dT%H:%M:%SZ')] $*"
  "$@"
}

mkdir -p "${RESULTS}" "${PROJECT_DIR}/logs"

run python3 "${SCRIPTS}/01_extract_reference.py" --config "${CONFIG}"
run python3 "${SCRIPTS}/02_select_features.py" --config "${CONFIG}"

run Rscript "${SCRIPTS}/03_cross_validate_gtm.R" --config "${CONFIG}"
run Rscript "${SCRIPTS}/03_plot_cross_validation.R" --config "${CONFIG}"
run Rscript "${SCRIPTS}/04_train_final_gtm.R" --config "${CONFIG}"
run python3 "${SCRIPTS}/04_extract_training_trace.py" --config "${CONFIG}"
run Rscript "${SCRIPTS}/04_plot_training_convergence.R" --config "${CONFIG}"

run python3 "${SCRIPTS}/05_prepare_external_reference.py" --config "${CONFIG}"
run Rscript "${SCRIPTS}/05_validate_external_pseudobulks.R" --config "${CONFIG}"
run Rscript "${SCRIPTS}/05_plot_external_validation.R" --config "${CONFIG}"

run python3 "${SCRIPTS}/07_prepare_bulk_counts.py" --config "${CONFIG}"
run python3 "${SCRIPTS}/07_encode_bulk.py" --config "${CONFIG}"
run Rscript "${SCRIPTS}/08_estimate_bulk_proportions.R" --config "${CONFIG}"
run Rscript "${SCRIPTS}/08_plot_bulk_proportions.R" --config "${CONFIG}"

run Rscript "${SCRIPTS}/10_reconstruct_celltype_profiles.R" --config "${CONFIG}"
run Rscript "${SCRIPTS}/11_analyze_reconstructed_trajectories.R" --config "${CONFIG}"
run Rscript "${SCRIPTS}/11_plot_reconstructed_trajectories.R" --config "${CONFIG}"

run python3 "${SCRIPTS}/12_prepare_direct_bulk_validation.py" --config "${CONFIG}"
run Rscript "${SCRIPTS}/13_analyze_direct_bulk_validation.R" --config "${CONFIG}"
run Rscript "${SCRIPTS}/13_plot_direct_bulk_validation.R" --config "${CONFIG}"

# Supplementary analysis of composition rather than reconstructed profiles.
run Rscript "${SCRIPTS}/09_analyze_developmental_proportions.R" --config "${CONFIG}"
run Rscript "${SCRIPTS}/09_plot_developmental_proportions.R" --config "${CONFIG}"

# Requires a verified external hormone-CpG genome build in pipeline.yaml.
run python3 "${SCRIPTS}/14_prepare_hormone_motif_validation.py" --config "${CONFIG}"
run Rscript "${SCRIPTS}/15_analyze_hormone_motif_validation.R" --config "${CONFIG}"
run Rscript "${SCRIPTS}/15_plot_hormone_motif_validation.R" --config "${CONFIG}"

echo "Pipeline complete. Results: ${RESULTS}"
