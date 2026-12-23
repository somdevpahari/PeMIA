#!/usr/bin/env bash
#SBATCH --job-name=pemia_med
#SBATCH --array=0-930%2
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --output=medoids_%A_%a.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the directory containing cluster.py}"
PY="${PY:-python3}"
OUT="${OUT:-$HOME/PeMIA_centers_931}"
"$PY" -u cluster.py run --index "${SLURM_ARRAY_TASK_ID:?Array index required}" --out "$OUT"
