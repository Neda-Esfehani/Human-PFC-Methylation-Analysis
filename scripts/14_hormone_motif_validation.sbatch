#!/usr/bin/env bash
#SBATCH --job-name=hormone-motif-validation
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/home/nedae/scratch/Thesis/logs/14_hormone_motif_%j.out
#SBATCH --error=/home/nedae/scratch/Thesis/logs/14_hormone_motif_%j.err

set -euo pipefail

module load StdEnv/2023 python/3.11 scipy-stack r/4.5.0

ROOT=/home/nedae/scratch/Thesis
CONFIG="$ROOT/config/pipeline.yaml"

python3 "$ROOT/scripts/14_prepare_hormone_motif_validation.py" --config "$CONFIG"
Rscript "$ROOT/scripts/15_analyze_hormone_motif_validation.R" --config "$CONFIG"
Rscript "$ROOT/scripts/15_plot_hormone_motif_validation.R" --config "$CONFIG"
