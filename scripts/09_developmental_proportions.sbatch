#!/usr/bin/env bash
#SBATCH --job-name=developmental-proportions
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/home/nedae/scratch/Thesis/logs/09_developmental_proportions_%j.out
#SBATCH --error=/home/nedae/scratch/Thesis/logs/09_developmental_proportions_%j.err

set -euo pipefail

module load StdEnv/2023 r/4.5.0

ROOT=/home/nedae/scratch/Thesis
CONFIG="$ROOT/config/pipeline.yaml"

Rscript "$ROOT/scripts/09_analyze_developmental_proportions.R" --config "$CONFIG"
Rscript "$ROOT/scripts/09_plot_developmental_proportions.R" --config "$CONFIG"
