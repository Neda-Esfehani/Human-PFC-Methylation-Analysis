#!/usr/bin/env bash
set -euo pipefail

CONFIG="${1:-/home/nedae/scratch/Thesis/config/pipeline.yaml}"
ROOT="/home/nedae/scratch/Thesis"
OUT="/home/nedae/scratch/Thesis/results"
RECON="$OUT/bulk/bulk_bidirectional_p40/inferGEx_full_reconstruction"

Rscript "$ROOT/scripts/04_reconstruction/02_test_developmental_reconstructed_features.R" \
  --config "$CONFIG" \
  --reconstruction-dir "$RECON"

Rscript "$ROOT/scripts/07_plots/02_plot_developmental_results.R" \
  --input-dir "$RECON/developmental_analysis"

Rscript "$ROOT/scripts/05_mdd/01_test_mdd_reconstructed_features.R" \
  --config "$CONFIG" \
  --reconstruction-dir "$RECON"

Rscript "$ROOT/scripts/05_mdd/02_test_mdd_celltype_proportions.R" \
  --config "$CONFIG" \
  --reconstruction-dir "$RECON"

Rscript "$ROOT/scripts/07_plots/03_plot_mdd_results.R" \
  --input-dir "$RECON/mdd_control_analysis"

# Replace --hormone-dmrs with the final BED/TSV used for the manuscript.
python3 "$ROOT/scripts/06_hormone/01_overlap_developmental_features_with_hormone_dmrs.py" \
  --top-features "$RECON/developmental_analysis/top_developmental_features.tsv" \
  --hormone-dmrs "$OUT/hormone_dmrs.tsv" \
  --out-dir "$RECON/hormone_overlap"

python3 "$ROOT/scripts/07_plots/04_plot_hormone_overlap.py" \
  --summary "$RECON/hormone_overlap/hormone_overlap_summary.tsv" \
  --out-dir "$RECON/hormone_overlap/figures"
