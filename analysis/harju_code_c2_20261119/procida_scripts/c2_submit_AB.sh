#!/bin/bash
# C2-A and C2-B on the Procida Slurm cluster (19 Nov).
#  A: truth = authors' model with t = 0 energies and NO sister-sister interaction energy (C1_NO_TRANS=1),
#     forks spread as measured or single; ori separation learned to the microscopy target. -> synthetic target
#     -> inference with the UNMODIFIED model (single fork, cold start from t = 0 energies, Hi-C learning 0.05).
#  B: truth = our Gaussian population layer (targets already in c2_inputs/infB_*), same inference.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c2
MAKE=~/harju_c1/c1_make.py
cd $B
build() { # name stage inputdir table it_steps mc_moves burn lr_hic sched no_trans
  local name=$1 t=$2 in=$3 table=$4 it=$5 mc=$6 burn=$7 lr=$8 sched=$9 notrans=${10}
  R=$B/runs/$name; rm -rf $R; mkdir -p $R
  ln -s $B/c2_inputs/$in $R/Input
  ln -s $B/c2_inputs/warm$t $R/warm
  C1_NO_TRANS=$notrans C1_SEP_LR=0.5 python3 $MAKE $R $t 30 $it $mc $burn $lr $table $sched > $R/make.log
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
for spec in spread:30:yes single:30:no spread:45:yes single:45:no; do
  IFS=: read src t table <<< "$spec"
  build fwdA_${src}_$t $t fwdA_${src}_$t $table 59 20000000 1000000000 0 const 1
  build infA_${src}_$t $t infA_${src}_$t no 119 20000000 1000000000 0.05 const 0
  build infB_${src}_$t $t infB_${src}_$t no 119 20000000 1000000000 0.05 const 0
  grep -c "C2-A: no sister-sister energy" $B/runs/fwdA_${src}_$t/build/energy_changes.h
done
for spec in spread:30 single:30 spread:45 single:45; do
  IFS=: read src t <<< "$spec"
  F=$(job fwdA_${src}_$t)
  T=$(target_job fwdA_${src}_$t infA_${src}_$t $t $F)
  job infA_${src}_$t $T
  job infB_${src}_$t
done
squeue -u $USER -o "%.8i %.20j %.8T %.10M %R" | grep -E "c2_|JOBID"
