#!/usr/bin/env bash
#SBATCH --job-name=gtm_external
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --output=logs/05_external_validation_%j.log

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-${SLURM_SUBMIT_DIR}}"
CONFIG="${1:-${PROJECT_DIR}/config/pipeline.yaml}"
cd "${PROJECT_DIR}"

module load StdEnv/2023 r/4.5.0

echo "[$(date -u '+%Y-%m-%dT%H:%M:%SZ')] Preparing independent external reference"
python3 scripts/05_prepare_external_reference.py --config "${CONFIG}"

echo "[$(date -u '+%Y-%m-%dT%H:%M:%SZ')] Running external pseudobulk validation"
Rscript scripts/05_validate_external_pseudobulks.R --config "${CONFIG}"

echo "[$(date -u '+%Y-%m-%dT%H:%M:%SZ')] Plotting external validation"
Rscript scripts/05_plot_external_validation.R --config "${CONFIG}"

echo "[$(date -u '+%Y-%m-%dT%H:%M:%SZ')] External validation complete"
