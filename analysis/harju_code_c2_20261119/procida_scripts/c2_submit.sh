#!/bin/bash
# C2 on the Procida Slurm cluster. Uses ~/harju_c1/c1_make.py (same audited build edits as C1) with
#   C1_SEP_LR=0.5: ori-separation learning to the microscopy target, averaged over replicated threads.
# Forward runs -> target-building jobs (afterok) -> inference runs (afterok). Real-map validation runs start at once.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c2
MAKE=~/harju_c1/c1_make.py
cd $B
build() { # name stage inputdir table it_steps mc_moves burn lr_hic sched
  local name=$1 t=$2 in=$3 table=$4 it=$5 mc=$6 burn=$7 lr=$8 sched=$9
  R=$B/runs/$name; rm -rf $R; mkdir -p $R
  ln -s $B/c2_inputs/$in $R/Input
  ln -s $B/c2_inputs/warm$t $R/warm
  C1_SEP_LR=0.5 python3 $MAKE $R $t 30 $it $mc $burn $lr $table $sched > $R/make.log
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
}
job() { # name [dependency]
  local name=$1 dep=$2 R=$B/runs/$1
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
  if [ -n "$dep" ]; then sbatch --parsable --dependency=afterok:$dep $R/job.sh; else sbatch --parsable $R/job.sh; fi
}
target_job() { # fwd_name inf_input_dir stage dependency
  local fwd=$1 in=$2 t=$3 dep=$4
  sbatch --parsable -J c2_tgt_$fwd -p Short -N 1 -c 1 --time=01:00:00 -o $B/runs/$fwd/target.out \
    --dependency=afterok:$dep --wrap "export PATH=/usr/bin:/bin; python3 $B/c2_build_target.py $B/runs/$fwd $B/c2_inputs/$in/processed_${t}min.txt 30 59"
}
# forward ("truth") runs: Hi-C learning off, 1e9 burn-in + 60 rounds x 2e7
build fwd_spread_30 30 fwd_spread_30 yes 59 20000000 1000000000 0 const
build fwd_single_30 30 fwd_single_30 no  59 20000000 1000000000 0 const
build fwd_spread_45 45 fwd_spread_45 yes 59 20000000 1000000000 0 const
# inference runs: cold start from t=0 energies, single fork, Hi-C learning 0.05, 1e9 burn-in + 120 rounds x 2e7
for spec in spread:30 single:30 real:30 spread:45 real:45; do
  IFS=: read src t <<< "$spec"
  build inf_${src}_$t $t inf_${src}_$t no 119 20000000 1000000000 0.05 const
done
F30=$(job fwd_spread_30); F30S=$(job fwd_single_30); F45=$(job fwd_spread_45)
T30=$(target_job fwd_spread_30 inf_spread_30 30 $F30)
T30S=$(target_job fwd_single_30 inf_single_30 30 $F30S)
T45=$(target_job fwd_spread_45 inf_spread_45 45 $F45)
job inf_real_30; job inf_real_45
job inf_spread_30 $T30; job inf_single_30 $T30S; job inf_spread_45 $T45
squeue -u $USER -o "%.8i %.18j %.8T %.10M %R" | grep -E "c2_|JOBID"
