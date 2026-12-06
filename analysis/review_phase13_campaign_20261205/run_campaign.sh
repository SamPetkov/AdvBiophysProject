#!/bin/bash
# Phase 13 hypothesis campaign, Tiers A + B (our review, 5 Dec 2026; brief approved by the user on 5 Dec 2026).
# Gemini's own Windows binary (sha256 4de35553...c520, copied unchanged to $R/bin) and Gemini's settings
# (16 replicas x 200 samples, burnin 25000, sweeps 2500, OMP 16 threads); only --seed differs.
# Runs and inputs live outside OneDrive in $R; only scripts and scores go into the project folder.
# Row 1 reruns Gemini's seed 601 first: if any contact map or the replica table is not byte-identical to
# Gemini's f13_ks020_L46p8_z2, the campaign stops before any new seed is run. Resumable: finished runs are skipped.
HERE="$(cd "$(dirname "$0")" && pwd)"
R=/c/Users/petko/sim_runs/phase13_campaign_20261205
EXE=$R/bin/track12c_fwd_3d_lef.exe
GEM="$HERE/../phase13_microscopic_closure_and_audit_20261126/track13c_runs/f13_ks020_L46p8_z2"
export OMP_NUM_THREADS=16
cd "$R/runs" || exit 1
tail -n +2 "$HERE/runlist_campaign.tsv" | while IFS=$'\t' read -r name bfile args tier; do
  [ -n "$name" ] || continue
  if [ -f "${name}_metrics.json" ]; then echo "SKIP $name (exists)"; continue; fi
  t0=$(date +%s)
  # $args is split into words on purpose.
  "$EXE" $args --barrier_file "../inputs/$bfile" --replicas 16 --samples 200 --burnin 25000 --sweeps 2500 \
      --out_prefix "$name" > "../logs/$name.out" 2>&1
  rc=$?
  echo "$name tier=$tier EXIT $rc ELAPSED $(( $(date +%s) - t0 ))s $(date +%H:%M)"
  if [ $rc -ne 0 ]; then echo "RUN_FAILED $name"; rm -f "${name}_metrics.json"; exit 2; fi
  if [ "$tier" = "repro" ]; then
    for s in contact_gauss22.txt contact_hard.txt contact_soft22.txt contact_soft28.txt replicas.csv; do
      if ! cmp -s "${name}_$s" "${GEM}_$s"; then
        echo "REPRO_FAIL $s differs from Gemini's seed-601 run; stopping before any new seed"
        mv "${name}_metrics.json" "${name}_metrics.json.repro_failed"
        exit 3
      fi
    done
    echo "REPRO_OK seed 601 byte-identical (4 contact maps + replica table)"
  fi
done || exit $?
echo ALL_DONE
