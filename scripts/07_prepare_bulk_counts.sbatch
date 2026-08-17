#!/usr/bin/env bash
#SBATCH --job-name=bulk-counts-27
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/home/nedae/scratch/Thesis/logs/07_prepare_bulk_counts_%j.out
#SBATCH --error=/home/nedae/scratch/Thesis/logs/07_prepare_bulk_counts_%j.err

set -euo pipefail

module load StdEnv/2023 scipy-stack/2025a
python3 /home/nedae/scratch/Thesis/scripts/07_prepare_bulk_counts.py \
  --config /home/nedae/scratch/Thesis/config/pipeline.yaml
