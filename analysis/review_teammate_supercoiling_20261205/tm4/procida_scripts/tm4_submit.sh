#!/bin/bash
# TM4 (6 Dec 2026): Gaussian truths with candidate fork mechanisms (tm4_prepare.py), analysed by the authors'
# unmodified single-fork inference exactly as C2-B / stage2_submit.sh (cold start from t = 0 energies, Hi-C learning
# 0.05, ori separation learned, 1e9 burn-in + 120 x 2e7 moves). Refuses to overwrite an existing run folder.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c2
MAKE=~/harju_c1/c1_make.py
cd $B
for cand in N1 SC10 SC100 SCLN NAP16 PLAT PULL GLOB SCLNNAP16 SCLNPLATGLOB; do
 for t in 30 45; do
  name=infM_TM4${cand}_$t
  R=$B/runs/$name
  if [ -e $R ]; then echo "$R exists, skipping"; continue; fi
  mkdir -p $R
  ln -s $B/c2_inputs/$name $R/Input
  ln -s $B/c2_inputs/warm$t $R/warm
  C1_NO_TRANS=0 C1_SEP_LR=0.5 python3 $MAKE $R $t 30 119 20000000 1000000000 0.05 no const > $R/make.log
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
  cat > $R/job.sh <<EOS
#!/bin/bash
#SBATCH -J tm4_${cand}_$t
#SBATCH -p Short
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --time=12:00:00
#SBATCH -o $R/slurm.out
cd $R
./build/chrom_maxent > run.log 2>&1
EOS
  sbatch $R/job.sh
 done
done
squeue -u $USER -o "%.8i %.20j %.8T %.10M %R" | grep -E "tm4_|JOBID"
