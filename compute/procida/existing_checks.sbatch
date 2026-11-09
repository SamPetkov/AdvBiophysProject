#!/bin/bash
#SBATCH --job-name=advbio-check
#SBATCH --partition=Short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=logs/check-%j.out
#SBATCH --error=logs/check-%j.err
set -euo pipefail
export PATH=/home/petkov/.local/bin:/usr/local/bin:/usr/bin:/bin
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
.venv/bin/python compute/procida/run_existing_checks.py
