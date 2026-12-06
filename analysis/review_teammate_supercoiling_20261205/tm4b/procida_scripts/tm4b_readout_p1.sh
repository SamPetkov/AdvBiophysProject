#!/bin/bash
# TM4b PARTIAL readout (the 18 runs finished by 14:30 on 6 Dec: NOMECH, N1, SCLN) on Procida (BRIEF.md section 10): the C1/C2 readout as deployed there on 20 Nov, one process
# per TM4b run (bands registered to each thread's own fork), on one compute node. Output: ~/harju_c2/tm4b_readout/<run>.json and .log. Our work, 6 Dec 2026.
#SBATCH -p Short
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --time=06:00:00
#SBATCH -J tm4b_readout_p1
#SBATCH -o /home/petkov/harju_c2/tm4b_readout/slurm_p1.out
export PATH=/usr/local/bin:/usr/bin:/bin
O=$HOME/harju_c2/tm4b_readout
cd $HOME/harju_c1/c1_readout_root
for r in $HOME/harju_c2/runs/infS_NOMECH_* $HOME/harju_c2/runs/infS_N1_* $HOME/harju_c2/runs/infS_SCLN_*; do
  n=$(basename $r)
  mkdir -p $O/sel/$n
  ln -sfn $r $O/sel/$n/$n
  C1_RUNS=$O/sel/$n C1_MANIFEST=$HOME/harju_c2/c2_inputs/manifest_tm4b.json \
  C1_WARM_FMT=$HOME/harju_c2/c2_inputs/warm{t}/Energies/energies_0.txt C1_OUT=$O/$n.json \
  python3 analysis/harju_code_c1_20261118/c1_readout.py > $O/$n.log 2>&1 &
done
wait
echo done
