#!/bin/bash
# Round 2 of C1: centred 30-min spread, 45-min single-fork control, and 80-round continuations of the
# two spread runs (from their round-80 configurations and energies; constant 2e7 moves per round).
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c1
cd $B
mk() { # name stage var table it_steps mc_moves burn schedule [init_src_run]
  local name=$1 t=$2 var=$3 table=$4 it=$5 mc=$6 burn=$7 sched=$8 src=$9
  R=$B/runs/$name; rm -rf $R; mkdir -p $R
  ln -s $B/c1_inputs/input_${var}_$t $R/Input
  ln -s $B/c1_inputs/warm$t $R/warm
  if [ -n "$src" ]; then
    ln -s $(ls -d $B/runs/$src/2026-*) $R/init
    python3 $B/c1_make.py $R $t 30 $it $mc $burn 0.05 $table $sched init 80 > $R/make.log
  else
    python3 $B/c1_make.py $R $t 30 $it $mc $burn 0.05 $table $sched > $R/make.log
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
mk spreadc_30 30 spreadc yes 80 4000000 1000000000 sqrt
mk theirs_45 45 theirs no 80 4000000 1000000000 sqrt
mk spread_45_cont 45 spread yes 79 20000000 10000000 const spread_45
mk spread_30_cont 30 spread yes 79 20000000 10000000 const spread_30
squeue -u $USER
