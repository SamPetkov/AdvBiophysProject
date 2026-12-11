#!/bin/bash
# Round 3 of C1 ("settle the spread fits"): ori-separation learning at the authors' rate (0.5, microscopy targets,
# averaged over replicated threads), 80-round continuations of spread/control runs, and fresh 120-round
# read-gain mixture runs (13 replicating + 17 non-replicating threads).
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c1
cd $B
mk() { # name stage inputvar table it_steps mc_moves burn sched [src_run src_iter]
  local name=$1 t=$2 var=$3 table=$4 it=$5 mc=$6 burn=$7 sched=$8 src=$9 srcit=${10}
  R=$B/runs/$name; rm -rf $R; mkdir -p $R
  ln -s $B/c1_inputs/input_${var}_${t}_sep $R/Input
  ln -s $B/c1_inputs/warm$t $R/warm
  if [ -n "$src" ]; then
    ln -s $(ls -d $B/runs/$src/2026-*) $R/init
    C1_SEP_LR=0.5 python3 $B/c1_make.py $R $t 30 $it $mc $burn 0.05 $table $sched init $srcit > $R/make.log
  else
    C1_SEP_LR=0.5 python3 $B/c1_make.py $R $t 30 $it $mc $burn 0.05 $table $sched > $R/make.log
  fi
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
  cat > $R/job.sh <<EOS
#!/bin/bash
#SBATCH -J c1_$name
#SBATCH -p Short
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --time=12:00:00
#SBATCH -o $R/slurm.out
cd $R
./build/chrom_maxent > run.log 2>&1
EOS
  sbatch $R/job.sh
}
mk spread_45__sep  45 spread  yes 79 20000000 10000000 const spread_45_cont 79
mk spreadc_30__sep 30 spreadc yes 79 20000000 10000000 const spreadc_30 80
mk theirs_45__sep  45 theirs  no  79 20000000 10000000 const theirs_45 80
mk theirs_30__sep  30 theirs  no  79 20000000 10000000 const theirs_30 80
mk mix_45__sep     45 mix     yes 119 20000000 1000000000 const
mk mixc_30__sep    30 mixc    yes 119 20000000 1000000000 const
squeue -u $USER
