#!/usr/bin/env bash
# Before running: set ROOT below and add `#SBATCH --account=<your-account>`
# for an Alliance/Slurm cluster.
#SBATCH --job-name=bulk-proportions
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=/path/to/project/logs/08_bulk_proportions_%j.out
#SBATCH --error=/path/to/project/logs/08_bulk_proportions_%j.err

set -euo pipefail

module load StdEnv/2023 scipy-stack/2025a r/4.5.0

ROOT=/path/to/project
CONFIG="$ROOT/config/pipeline.yaml"

python3 "$ROOT/scripts/07_encode_bulk.py" --config "$CONFIG"
Rscript "$ROOT/scripts/08_estimate_bulk_proportions.R" --config "$CONFIG"
Rscript "$ROOT/scripts/08_plot_bulk_proportions.R" --config "$CONFIG"
