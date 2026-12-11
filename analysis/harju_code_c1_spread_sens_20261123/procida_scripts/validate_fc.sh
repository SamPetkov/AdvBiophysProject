#!/bin/bash
# Validation of the fork-coupled separation patch (declared in docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md).
# Short fixed-seed runs (2 rounds x 2e5 moves, 2e5 burn-in, separation learning 0.5, gDNA forks):
#   orig, orig2 : unpatched build, fixed seed only (orig2 checks that a fixed seed is deterministic)
#   ones        : patched build, all factors 1.0      -> must be byte-identical to orig
#   grad        : patched build, V2 factors           -> must log its factors and differ
# Run inside one Slurm allocation. Writes only under ~/harju_c1s/fc_validate.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c1s
C=~/harju_c1
V=$B/fc_validate
rm -rf $V; mkdir -p $V
for v in orig orig2 ones grad; do
  R=$V/$v; mkdir -p $R
  ln -s $B/inputs/input_gdna_30_sep $R/Input; ln -s $C/c1_inputs/warm30 $R/warm
  C1_SEP_LR=0.5 python3 $C/c1_make.py $R 30 30 1 200000 200000 0.05 yes const > $R/make.log
  case $v in
    orig|orig2) python3 $B/sep_factor_patch.py $R/build --seed-only ;;
    *) python3 $B/sep_factor_patch.py $R/build --fixed-seed ;;
  esac
  python3 $B/fc_factors.py $v $R/sep_factor.txt
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
done
for v in orig orig2 ones grad; do (cd $V/$v && ./build/chrom_maxent > run.log 2>&1); echo "ran $v"; done
cmpdir() { # a b
  local a=$(ls -d $V/$1/2026-*) b=$(ls -d $V/$2/2026-*) bad=0
  for d in Energies Contacts Positions Configurations; do
    if diff -rq $a/$d $b/$d > /dev/null; then echo "$1 vs $2 $d identical ($(ls $a/$d | wc -l) files)"; else echo "$1 vs $2 $d DIFFER"; bad=1; fi
  done
  return $bad
}
cmpdir orig orig2 || true
cmpdir orig ones || true
cmpdir orig grad || true
grep "C1-F sep factors" $V/grad/run.log | cut -c1-200
grep "C1-F sep factors" $V/ones/run.log | cut -c1-120
