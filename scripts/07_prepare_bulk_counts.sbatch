#!/usr/bin/env bash
# Before running: set the paths below and add `#SBATCH --account=<your-account>`
# for an Alliance/Slurm cluster.
#SBATCH --job-name=bulk-counts-27
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/path/to/project/logs/07_prepare_bulk_counts_%j.out
#SBATCH --error=/path/to/project/logs/07_prepare_bulk_counts_%j.err

set -euo pipefail

module load StdEnv/2023 scipy-stack/2025a

ROOT=/path/to/project
CONFIG="$ROOT/config/pipeline.yaml"

python3 "$ROOT/scripts/07_prepare_bulk_counts.py" --config "$CONFIG"
