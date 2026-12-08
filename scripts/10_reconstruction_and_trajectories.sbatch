#!/usr/bin/env bash
# Before running: set ROOT below and add `#SBATCH --account=<your-account>`
# for an Alliance/Slurm cluster.
#SBATCH --job-name=gtm-reconstruction
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --output=/path/to/project/logs/10_reconstruction_%j.out
#SBATCH --error=/path/to/project/logs/10_reconstruction_%j.err

set -euo pipefail

module load StdEnv/2023 r/4.5.0

ROOT=/path/to/project
CONFIG="$ROOT/config/pipeline.yaml"

Rscript "$ROOT/scripts/10_reconstruct_celltype_profiles.R" --config "$CONFIG"
Rscript "$ROOT/scripts/11_analyze_reconstructed_trajectories.R" --config "$CONFIG"
Rscript "$ROOT/scripts/11_plot_reconstructed_trajectories.R" --config "$CONFIG"
