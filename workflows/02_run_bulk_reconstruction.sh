#!/usr/bin/env bash
set -euo pipefail

CONFIG="${1:-/home/nedae/scratch/Thesis/config/pipeline.yaml}"
ROOT="/home/nedae/scratch/Thesis"
OUT="/home/nedae/scratch/Thesis/results"

# Optional if a compatible per-chromosome bulk cache already exists.
python3 "$ROOT/scripts/03_bulk/01_extract_bulk_methylation.py" \
  --config "$CONFIG" \
  --run-tag bulk_raw_cache

python3 "$ROOT/scripts/03_bulk/02_binarize_bulk_bidirectional.py" \
  --old-bulk-dir "$OUT/bulk/bulk_raw_cache" \
  --old-features-tsv "$OUT/reference_features/features_bin_only.tsv" \
  --new-features-tsv "$OUT/reference_features/features.tsv" \
  --new-bulk-dir "$OUT/bulk/bulk_bidirectional_p40" \
  --percentile 40 \
  --min-bin-coverage 10

Rscript "$ROOT/scripts/03_bulk/03_infer_bulk_celltype_proportions.R" \
  --config "$CONFIG" \
  --full-model-dir "$OUT/reference_features/full_model" \
  --bulk-dir "$OUT/bulk/bulk_bidirectional_p40"

Rscript "$ROOT/scripts/04_reconstruction/01_reconstruct_celltype_profiles.R" \
  --config "$CONFIG" \
  --model-dir "$OUT/reference_features/full_model" \
  --bulk-dir "$OUT/bulk/bulk_bidirectional_p40" \
  --out-dir "$OUT/bulk/bulk_bidirectional_p40/inferGEx_full_reconstruction"
