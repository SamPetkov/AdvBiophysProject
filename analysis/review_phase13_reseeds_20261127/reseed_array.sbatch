#!/bin/bash
# Reseeds of Gemini's Phase 13C 3D runs (our review, 27 Nov 2026). Settings are Gemini's exact ones
# (track12c_fwd_3d_lef, 16 replicas x 200 samples, burnin 25000, sweeps 2500); only --seed differs,
# except task 0, which reruns Gemini's seed 601 as a reproduction check of this build.
#SBATCH --job-name=r13seed
#SBATCH --partition=Short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=02:00:00
#SBATCH --array=0-21%8
#SBATCH --output=logs/r13seed_%a.out

cd "$HOME/review_p13_reseeds_20261127" || exit 1
line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 2))p" runlist.tsv)
IFS=$'\t' read -r name bfile args <<< "$line"
[ -n "$name" ] || { echo "no run for task $SLURM_ARRAY_TASK_ID"; exit 1; }
export OMP_NUM_THREADS=16
echo "TASK $SLURM_ARRAY_TASK_ID $name $bfile $args HOST $(hostname)"
t0=$(date +%s)
# $args is split into words on purpose.
./track12c_fwd_3d_lef $args --barrier_file "$bfile" --replicas 16 --samples 200 --burnin 25000 --sweeps 2500 \
    --out_prefix "runs/$name"
rc=$?
echo "EXIT $rc ELAPSED $(( $(date +%s) - t0 ))s"
exit $rc
