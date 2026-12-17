#!/bin/bash
#SBATCH --job-name=aim3_cellchat
#SBATCH --partition=short
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=160G
#SBATCH --output=/scratch/dineshkumar.de/pdac-atlas/logs/aim3_%j.out
#SBATCH --error=/scratch/dineshkumar.de/pdac-atlas/logs/aim3_%j.err

set -euo pipefail

cd /scratch/dineshkumar.de/pdac-atlas
mkdir -p logs/runs results/tables results/figures

source activate /scratch/dineshkumar.de/conda-envs/pdac-atlas

echo "host:    $(hostname)"
echo "started: $(date)"
echo "python:  $(which python)"
python -c "import liana; print('liana', liana.__version__)"
echo "------------------------------------------------------------"

python scripts/aim3_cellchat.py 2>&1 \
  | tee "logs/runs/aim3_cellchat_$(date +%Y%m%d_%H%M).log"

echo "------------------------------------------------------------"
echo "finished: $(date)"
