#!/usr/bin/env bash
set -euo pipefail

CONFIG="${1:-/home/nedae/scratch/Thesis/config/pipeline.yaml}"
ROOT="/home/nedae/scratch/Thesis"
OUT="/home/nedae/scratch/Thesis/results"

python3 "$ROOT/scripts/01_training/01_extract_single_cell_methylation.py" \
  --config "$CONFIG" \
  --run-tag single_cell_bidirectional

python3 "$ROOT/scripts/01_training/02_select_celltype_features.py" \
  --in-dir "$OUT/single_cell_bidirectional" \
  --out-dir "$OUT/reference_features" \
  --top-k-per-celltype 500 \
  --channel-policy hybrid_option_c

Rscript "$ROOT/scripts/01_training/03_train_reference_cv.R" \
  --config "$CONFIG" \
  --extraction-dir "$OUT/reference_features" \
  --cv-tag cv_reference

Rscript "$ROOT/scripts/07_plots/01_plot_cv_diagnostics.R" \
  --cv-dir "$OUT/reference_features/cv_reference"

Rscript "$ROOT/scripts/01_training/04_train_reference_full.R" \
  --config "$CONFIG" \
  --extraction-dir "$OUT/reference_features" \
  --out-tag full_model
