#!/bin/bash
# COH readout on Procida (BRIEF.md section 10.1 follow-up): the C1/C2 readout as deployed on 20 Nov, one process per run.
# per TM4b run (bands registered to each thread's own fork), on one compute node. Output: ~/harju_c2/coh_readout/<run>.json and .log. Our work, 6 Dec 2026.
#SBATCH -p Short
#SBATCH -N 1
#SBATCH -c 4
#SBATCH --time=06:00:00
#SBATCH -J coh_readout
#SBATCH -o /home/petkov/harju_c2/coh_readout/slurm.out
export PATH=/usr/local/bin:/usr/bin:/bin
O=$HOME/harju_c2/coh_readout
cd $HOME/harju_c1/c1_readout_root
for r in $HOME/harju_c2/runs/infM_COH*; do
  n=$(basename $r)
  mkdir -p $O/sel/$n
  ln -sfn $r $O/sel/$n/$n
  C1_RUNS=$O/sel/$n C1_MANIFEST=$HOME/harju_c2/c2_inputs/manifest_coh.json \
  C1_WARM_FMT=$HOME/harju_c2/c2_inputs/warm{t}/Energies/energies_0.txt C1_OUT=$O/$n.json \
  python3 analysis/harju_code_c1_20261118/c1_readout.py > $O/$n.log 2>&1 &
done
wait
echo done
