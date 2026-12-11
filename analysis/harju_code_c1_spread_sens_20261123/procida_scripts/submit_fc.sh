#!/bin/bash
# Fork-coupled ori separation (declared in docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md before submission).
# Variants gate (V1) and grad (V2), seeds s1-s3, each as gdna_30__sep -> gdna_30__sepcont:
#   stage 1  gdna_30__<v>_sN      sep learning 0.5, 160 rounds x 2e7, 1e9 burn-in, Hi-C LR 0.05 const, gDNA forks
#   stage 2  gdna_30__<v>cont_sN  80 rounds from stage-1 iteration 159, 1e7 burn-in, afterok on stage 1
# Both stages: c1_make.py, then sep_factor_patch.py (validated by validate_fc.sh), factors from fc_factors.py.
# Seed guard as before (lock, >= 45 s between logged starts). Writes only under ~/harju_c1s/runs_fc.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c1s
C=~/harju_c1
RF=$B/runs_fc
mkdir -p $RF
k=0
header() { cat <<EOS
#!/bin/bash
#SBATCH -J c1f_$1
#SBATCH -p Short
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --time=12:00:00
#SBATCH -o $RF/$1/slurm.out
export PATH=/usr/local/bin:/usr/bin:/bin:\$PATH
cd $RF/$1
EOS
}
guard() { cat <<EOS
until mkdir $B/seedlock 2>/dev/null; do sleep 2; done
while true; do
  now=\$(date +%s); last=\$(tail -n 1 $B/seedlog.txt 2>/dev/null | awk '{print \$1}'); last=\${last:-0}
  [ \$((now - last)) -ge 45 ] && break
  sleep 5
done
echo "\$(date +%s) $1 \$(hostname)" >> $B/seedlog.txt
(sleep 3; rmdir $B/seedlock) &
./build/chrom_maxent > run.log 2>&1
EOS
}
prep() { # rundir variant c1_make-args...
  local R=$1 v=$2; shift 2
  ln -s $B/inputs/input_gdna_30_sep $R/Input; ln -s $C/c1_inputs/warm30 $R/warm
  C1_SEP_LR=0.5 python3 $C/c1_make.py $R "$@" > $R/make.log
  python3 $B/sep_factor_patch.py $R/build >> $R/make.log
  python3 $B/fc_factors.py $v $R/sep_factor.txt >> $R/make.log
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
}
for v in gate grad; do
  for s in s1 s2 s3; do
    n=gdna_30__${v}_$s; R=$RF/$n; rm -rf "$R"; mkdir -p "$R"
    prep $R $v 30 30 159 20000000 1000000000 0.05 yes const
    { header $n; guard $n; } > $R/job.sh
    j1=$(sbatch --parsable --begin=now+$((k * 60)) $R/job.sh); k=$((k + 1)); echo "submitted $j1 $n"

    n2=gdna_30__${v}cont_$s; R2=$RF/$n2; rm -rf "$R2"; mkdir -p "$R2"
    prep $R2 $v 30 30 79 20000000 10000000 0.05 yes const init 159
    { header $n2; echo "ln -sfn \$(ls -d $R/2026-*) $R2/init"; guard $n2; } > $R2/job.sh
    j2=$(sbatch --parsable --dependency=afterok:$j1 $R2/job.sh); echo "submitted $j2 $n2 (after $j1)"
  done
done
squeue -u $USER -o "%.8i %.26j %.8T %.10M %R" | grep -E "c1f_|JOBID"
