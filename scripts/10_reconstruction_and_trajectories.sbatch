#!/usr/bin/env bash
#SBATCH --job-name=gtm-reconstruction
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --output=/home/nedae/scratch/Thesis/logs/10_reconstruction_%j.out
#SBATCH --error=/home/nedae/scratch/Thesis/logs/10_reconstruction_%j.err

set -euo pipefail

module load StdEnv/2023 r/4.5.0

ROOT=/home/nedae/scratch/Thesis
CONFIG="$ROOT/config/pipeline.yaml"

Rscript "$ROOT/scripts/10_reconstruct_celltype_profiles.R" --config "$CONFIG"
Rscript "$ROOT/scripts/11_analyze_reconstructed_trajectories.R" --config "$CONFIG"
Rscript "$ROOT/scripts/11_plot_reconstructed_trajectories.R" --config "$CONFIG"
