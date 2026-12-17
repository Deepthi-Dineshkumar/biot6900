#!/bin/bash
#SBATCH --job-name=aim1_stageB
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/dineshkumar.de/pdac-atlas/logs/stageB_%j.out
#SBATCH --error=/scratch/dineshkumar.de/pdac-atlas/logs/stageB_%j.err

set -euo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /scratch/dineshkumar.de/conda-envs/pdac-atlas

cd /scratch/dineshkumar.de/pdac-atlas
mkdir -p logs processed/aim1

echo "host: $(hostname)"
echo "start: $(date)"
python -c "import torch; print('torch', torch.__version__, 'cuda', torch.cuda.is_available())" || true

python scripts/aim1_atlas.py --stage B

echo "end: $(date)"
