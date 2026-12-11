#!/bin/bash
# Head-node watcher: waits until no c1f_ jobs remain (ignoring continuations whose dependency can never be met),
# then runs the C1 readout over ~/harju_c1s/runs_fc and the arm-span geometry, and writes a marker.
export PATH=/usr/local/bin:/usr/bin:/bin
rm -f $HOME/harju_c1s/fc_done.txt
sleep 60
while squeue -u petkov -h -o "%j %r" | grep "^c1f_" | grep -vq DependencyNeverSatisfied; do sleep 120; done
cd $HOME/harju_c1/c1_readout_root
C1_RUNS=$HOME/harju_c1s/runs_fc C1_MANIFEST=$HOME/harju_c1s/manifest.json C1_WARM_FMT=$HOME/harju_c1/c1_inputs/warm{t}/Energies/energies_0.txt C1_OUT=$HOME/harju_c1s/c1s_fc_readout.json python3 analysis/harju_code_c1_20261118/c1_readout.py > $HOME/harju_c1s/c1s_fc_readout.log 2>&1
r1=$?
cd $HOME/harju_c1s && ARM_SPAN_SET=fc nice python3 arm_span.py > arm_span_fc.log 2>&1
r2=$?
echo "exit $r1 $r2 $(date)" > $HOME/harju_c1s/fc_done.txt
sacct -u petkov -S 2026-11-25 -X -o JobID,JobName%28,State,Start,End | grep -E "c1f_|JobID" >> $HOME/harju_c1s/fc_done.txt
for d in $HOME/harju_c1s/runs_fc/*/; do echo "$(basename $d) sep $(cat $(ls -v $d/2026-*/Energies/sep_energ_*_site1220.txt 2>/dev/null | tail -n 1) 2>/dev/null)" >> $HOME/harju_c1s/fc_done.txt; done
