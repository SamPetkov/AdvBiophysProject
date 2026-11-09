#!/bin/bash
#SBATCH --job-name=advbio-replay
#SBATCH --partition=Short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:02:00
#SBATCH --output=logs/replay-%j.out
#SBATCH --error=logs/replay-%j.err
set -euo pipefail
export PATH=/home/petkov/.local/bin:/usr/local/bin:/usr/bin:/bin
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
/home/petkov/codex_runs/advbio_inheritance_20261109_2600621_140518/.venv/bin/python -c 'import hashlib,json,pathlib; m=json.loads(pathlib.Path("deployment_manifest.json").read_text()); assert all(hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()==h for p,h in m["sha256"].items())'
/home/petkov/codex_runs/advbio_inheritance_20261109_2600621_140518/.venv/bin/python -m unittest discover -s compute/procida -p test_inheritance.py -v
/home/petkov/codex_runs/advbio_inheritance_20261109_2600621_140518/.venv/bin/python compute/procida/analyze_inheritance.py --source /home/petkov/codex_runs/advbio_inheritance_20261109_2600621_140518/inheritance_results --output replay_analysis
