#!/bin/bash
# Build and submit the C1 runs on the Procida Slurm cluster (one node per run, 30 threads).
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c1
cd $B
for spec in spread:30:yes theirs:30:no median:30:no spread:10:yes theirs:10:no spread:45:yes; do
  IFS=: read var t table <<< "$spec"
  R=$B/runs/${var}_$t; rm -rf $R; mkdir -p $R
  ln -s $B/c1_inputs/input_${var}_$t $R/Input
  ln -s $B/c1_inputs/warm$t $R/warm
  python3 $B/c1_make.py $R $t 30 80 4000000 1000000000 0.05 $table sqrt > $R/make.log
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
  cat > $R/job.sh <<EOS
#!/bin/bash
#SBATCH -J c1_${var}_$t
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
squeue -u $USER
