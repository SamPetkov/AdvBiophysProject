#!/bin/bash
#SBATCH --job-name=advbio-inherit
#SBATCH --partition=Short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --output=logs/inheritance-%j.out
#SBATCH --error=logs/inheritance-%j.err
set -euo pipefail
export PATH=/home/petkov/.local/bin:/usr/local/bin:/usr/bin:/bin
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
.venv/bin/python -m unittest discover -s compute/procida -p test_inheritance.py -v
.venv/bin/python -u compute/procida/run_inheritance.py --output inheritance_results
