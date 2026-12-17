#!/bin/bash
#SBATCH --job-name=aim2b_clf
#SBATCH --partition=short
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --output=/scratch/dineshkumar.de/pdac-atlas/logs/aim2b_%j.out
#SBATCH --error=/scratch/dineshkumar.de/pdac-atlas/logs/aim2b_%j.err

set -eo pipefail

PROJ=/scratch/dineshkumar.de/pdac-atlas
ENV=/scratch/dineshkumar.de/conda-envs/pdac-atlas
PY="$ENV/bin/python"

cd "$PROJ"
mkdir -p logs/runs results/tables results/figures

# No `source activate`: the batch shell does not inherit conda's shell
# functions, which is what killed job 12581633 at line 16. Calling the
# environment's interpreter directly needs no activation and cannot fail
# that way. PATH is set so any subprocess finds the env's binaries too.
export PATH="$ENV/bin:$PATH"

if [ ! -x "$PY" ]; then
  echo "FATAL: no interpreter at $PY" >&2
  exit 1
fi

echo "host:    $(hostname)"
echo "started: $(date)"
echo "python:  $PY"
"$PY" -c "import sys; print('version', sys.version.split()[0])"
"$PY" -c "import scanpy, sklearn; print('scanpy', scanpy.__version__, '| sklearn', sklearn.__version__)"
"$PY" -c "import xgboost; print('xgboost', xgboost.__version__)" \
  || echo "WARNING: xgboost missing -- script will fall back to HistGradientBoosting"
"$PY" -c "import shap; print('shap', shap.__version__)" \
  || echo "WARNING: shap missing -- script will fall back to permutation importance"
echo "------------------------------------------------------------"

"$PY" scripts/aim2b_classifier.py 2>&1 \
  | tee "logs/runs/aim2b_$(date +%Y%m%d_%H%M).log"

echo "------------------------------------------------------------"
echo "finished: $(date)"
