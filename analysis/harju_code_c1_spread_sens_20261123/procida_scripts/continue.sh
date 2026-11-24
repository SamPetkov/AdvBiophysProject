#!/bin/bash
# Follow-up (declared after the first readout): 80-round continuation of the unsettled gdna_30__sep run, as C1 round 3
# continued its runs (same protocol: Hi-C LR 0.05 const, ori-separation learning 0.5, 1e7 burn-in, 2e7 moves/round),
# starting from its last saved iteration (159). Same decision rule as the brief. Writes only under ~/harju_c1s.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c1s
C=~/harju_c1
src=gdna_30__sep
R=$B/runs/gdna_30__sepcont
rm -rf "$R"; mkdir -p "$R"
ln -s $B/inputs/input_gdna_30_sep $R/Input
ln -s $C/c1_inputs/warm30 $R/warm
ln -s $(ls -d $B/runs/$src/2026-*) $R/init
C1_SEP_LR=0.5 python3 $C/c1_make.py $R 30 30 79 20000000 10000000 0.05 yes const init 159 > $R/make.log
(cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
cat > $R/job.sh <<EOS
#!/bin/bash
#SBATCH -J c1s_gdna_30_cont
#SBATCH -p Short
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --time=12:00:00
#SBATCH -o $R/slurm.out
cd $R
./build/chrom_maxent > run.log 2>&1
EOS
sbatch $R/job.sh
squeue -u $USER -o "%.8i %.20j %.8T %.10M %R" | grep -E "c1s_|JOBID"
