#!/bin/bash
# Head-node watcher: waits until no c1r_ jobs remain, runs the C1 readout over ~/harju_c1s/runs_ref, writes a marker.
export PATH=/usr/local/bin:/usr/bin:/bin
rm -f $HOME/harju_c1s/ref_readout_done.txt
sleep 60
while squeue -u petkov -h -o "%j %r" | grep "^c1r_" | grep -vq DependencyNeverSatisfied; do sleep 120; done
cd $HOME/harju_c1/c1_readout_root
C1_RUNS=$HOME/harju_c1s/runs_ref C1_MANIFEST=$HOME/harju_c1s/manifest.json C1_WARM_FMT=$HOME/harju_c1/c1_inputs/warm{t}/Energies/energies_0.txt C1_OUT=$HOME/harju_c1s/c1s_ref_readout.json python3 analysis/harju_code_c1_20261118/c1_readout.py > $HOME/harju_c1s/c1s_ref_readout.log 2>&1
echo "exit $? $(date)" > $HOME/harju_c1s/ref_readout_done.txt
sacct -u petkov -S 2026-11-24 -X -o JobID,JobName%28,State,Start,End | grep -E "c1r_|JobID" >> $HOME/harju_c1s/ref_readout_done.txt
