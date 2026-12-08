#!/usr/bin/env bash
# Before running: set ROOT below and add `#SBATCH --account=<your-account>`
# for an Alliance/Slurm cluster.
#SBATCH --job-name=hormone-motif-validation
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/path/to/project/logs/14_hormone_motif_%j.out
#SBATCH --error=/path/to/project/logs/14_hormone_motif_%j.err

set -euo pipefail

module load StdEnv/2023 python/3.11 scipy-stack r/4.5.0

ROOT=/path/to/project
CONFIG="$ROOT/config/pipeline.yaml"

python3 "$ROOT/scripts/14_prepare_hormone_motif_validation.py" --config "$CONFIG"
Rscript "$ROOT/scripts/15_analyze_hormone_motif_validation.R" --config "$CONFIG"
