#!/usr/bin/env bash
# Before running: set ROOT below and add `#SBATCH --account=<your-account>`
# for an Alliance/Slurm cluster.
#SBATCH --job-name=direct-bulk-validation
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/path/to/project/logs/12_direct_bulk_%j.out
#SBATCH --error=/path/to/project/logs/12_direct_bulk_%j.err

set -euo pipefail

module load StdEnv/2023 python/3.11 scipy-stack r/4.5.0

ROOT=/path/to/project
CONFIG="$ROOT/config/pipeline.yaml"

python3 "$ROOT/scripts/12_prepare_direct_bulk_validation.py" --config "$CONFIG"
Rscript "$ROOT/scripts/13_analyze_direct_bulk_validation.R" --config "$CONFIG"
