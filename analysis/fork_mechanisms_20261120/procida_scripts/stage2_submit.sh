#!/bin/bash
# Fork-mechanism brief, Stage 2: Gaussian truths (T1 with read gain a = 0.44; M2 kappa = -0.4 with a = 1) analysed
# by the authors' unmodified single-fork inference, exactly as C2-B (cold start from t = 0 energies, Hi-C learning
# 0.05, ori separation learned, 1e9 burn-in + 120 x 2e7 moves). Compare with infB_spread (T1, a = 1) and inf_real.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c2
MAKE=~/harju_c1/c1_make.py
cd $B
for name in infM_T1gain_30 infM_T1gain_45 infM_M2k04_30 infM_M2k04_45; do
  t=${name##*_}
  R=$B/runs/$name; rm -rf $R; mkdir -p $R
  ln -s $B/c2_inputs/$name $R/Input
  ln -s $B/c2_inputs/warm$t $R/warm
  C1_NO_TRANS=0 C1_SEP_LR=0.5 python3 $MAKE $R $t 30 119 20000000 1000000000 0.05 no const > $R/make.log
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
  cat > $R/job.sh <<EOS
#!/bin/bash
#SBATCH -J c2_$name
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
squeue -u $USER -o "%.8i %.20j %.8T %.10M %R" | grep -E "c2_|JOBID"
