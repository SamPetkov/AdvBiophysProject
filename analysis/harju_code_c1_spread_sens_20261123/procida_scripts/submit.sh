#!/bin/bash
# C1 spread sensitivity (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md): C1 round-3 protocol (warm start from the
# authors' energies, Hi-C LR 0.05 const, ori-separation learning 0.5 averaged over replicated threads, 1e9 burn-in,
# 160 rounds x 2e7 moves) with gDNA-based fork tables. Inputs = C1's input dirs with the fork table replaced.
# Expects ~/harju_c1s/tables/<run>.txt (from prepare.py). Writes only under ~/harju_c1s.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c1s
C=~/harju_c1
mkdir -p $B/inputs $B/runs
for name in gdna_30 gdnac_30 gdnaw_30 gdna_45; do
  t=${name##*_}
  if [ "$t" = 30 ]; then src=input_spreadc_30_sep; else src=input_spread_45_sep; fi
  I=$B/inputs/input_${name}_sep
  rm -rf "$I"; cp -r $C/c1_inputs/$src "$I"
  cp $B/tables/$name.txt "$I/fork_distributions/c1_stage_$t.txt"
  R=$B/runs/${name}__sep
  rm -rf "$R"; mkdir -p "$R"
  ln -s "$I" $R/Input
  ln -s $C/c1_inputs/warm$t $R/warm
  C1_SEP_LR=0.5 python3 $C/c1_make.py $R $t 30 159 20000000 1000000000 0.05 yes const > $R/make.log
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
  cat > $R/job.sh <<EOS
#!/bin/bash
#SBATCH -J c1s_$name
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
squeue -u $USER -o "%.8i %.20j %.8T %.10M %R" | grep -E "c1s_|JOBID"
