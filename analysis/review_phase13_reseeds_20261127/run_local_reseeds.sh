#!/bin/bash
# Local reruns of the reseeds with Gemini's own Windows binary (our review, 28 Nov 2026).
# The Procida build (g++ 8.3 / glibc) does not reproduce Gemini's runs bit for bit because exp/log/sin/cos
# differ between glibc and the Windows UCRT; this binary does (seed 601 reproduced byte for byte).
# Same runlist.tsv as the Procida array; task 0 (seed-601 repro) is skipped here (already done).
cd "$(dirname "$0")/runs_local" || exit 1
EXE=../../phase12_microscopic_sphase_and_cliff_3d_20261126/track12c_fwd_3d_lef.exe
export OMP_NUM_THREADS=16
tail -n +3 ../runlist.tsv | while IFS=$'\t' read -r name bfile args; do
  [ -n "$name" ] || continue
  [ -f "${name}_metrics.json" ] && { echo "SKIP $name (exists)"; continue; }
  case "$bfile" in
    inputs13/*) b=../../phase13_microscopic_closure_and_audit_20261126/track13c_inputs/${bfile#inputs13/} ;;
    inputs12/*) b=../../phase12_microscopic_sphase_and_cliff_3d_20261126/track12c_inputs/${bfile#inputs12/} ;;
  esac
  t0=$(date +%s)
  $EXE $args --barrier_file "$b" --replicas 16 --samples 200 --burnin 25000 --sweeps 2500 \
      --out_prefix "$name" > "../logs_local/$name.out" 2>&1
  rc=$?
  echo "$name EXIT $rc ELAPSED $(( $(date +%s) - t0 ))s"
done
echo ALL_DONE
