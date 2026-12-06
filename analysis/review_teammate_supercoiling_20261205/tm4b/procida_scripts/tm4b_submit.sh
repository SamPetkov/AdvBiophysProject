#!/bin/bash
# TM4b (BRIEF.md section 10; 6-7 Dec 2026): the TM4 targets analysed by the authors' inference WITH the measured
# fork spread (per-thread fork table, the C1 switch of c1_make.py), 3 replicate runs each. Everything else as
# tm4_submit.sh / C2-B: cold start from t = 0 energies, Hi-C learning 0.05, ori separation learned, 1e9 burn-in +
# 120 x 2e7 moves. Inputs are assembled here from existing folders (target map + separations from SRC, fork table
# from fwd_spread_<t>). The authors' code seeds thread i with (start time in s) + i, so each job waits a different
# multiple of 45 s before starting and records its start time. Refuses to overwrite.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c2
MAKE=~/harju_c1/c1_make.py
cd $B
idx=0
for spec in NOMECH:infB_spread N1:infM_TM4N1 SCLN:infM_TM4SCLN SCLNPLATGLOB:infM_TM4SCLNPLATGLOB REAL:inf_real; do
 IFS=: read cand src <<< "$spec"
 for t in 30 45; do
  key=infS_${cand}_$t
  I=$B/c2_inputs/$key
  if [ ! -e $I ]; then
    mkdir -p $I
    cp $B/c2_inputs/${src}_$t/processed_${t}min.txt $I/
    cp -r $B/c2_inputs/${src}_$t/crescentus_separations_3 $I/
    cp -r $B/c2_inputs/fwd_spread_$t/fork_distributions $I/
  fi
  for s in 1 2 3; do
   name=${key}__s$s
   R=$B/runs/$name
   idx=$((idx+1))
   if [ -e $R ]; then echo "$R exists, skipping"; continue; fi
   mkdir -p $R
   ln -s $I $R/Input
   ln -s $B/c2_inputs/warm$t $R/warm
   C1_NO_TRANS=0 C1_SEP_LR=0.5 python3 $MAKE $R $t 30 119 20000000 1000000000 0.05 yes const > $R/make.log
   (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
   cat > $R/job.sh <<EOS
#!/bin/bash
#SBATCH -J tm4b_${cand}_${t}_s$s
#SBATCH -p Short
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --time=12:00:00
#SBATCH -o $R/slurm.out
cd $R
sleep $((idx*45))
date +%s > start_epoch.txt
./build/chrom_maxent > run.log 2>&1
EOS
   sbatch $R/job.sh
  done
 done
done
squeue -u $USER -o "%.8i %.24j %.8T %.10M %R" | grep -E "tm4b_|JOBID"
