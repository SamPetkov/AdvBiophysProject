#!/bin/bash
# Seed replicates of the full-separation references (declared in docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md
# before submission), each with its original protocol:
#   gdna_30__sep_sN      as submit.sh   (sep learning 0.5, 160 rounds x 2e7, 1e9 burn-in)
#   gdna_30__sepcont_sN  as continue.sh (80 rounds from stage-1 iteration 159, 1e7 burn-in), afterok on stage 1;
#                        the init link to stage 1's dated output folder is made at run time
#   theirs_30__ref_sN    as c1_submit.sh (separation fixed at -1.042, 80 rounds x 4e6, sqrt, 1e9 burn-in)
# Seed guard as submit_septest_seeds.sh (lock, >= 45 s between logged starts). Writes only under ~/harju_c1s.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c1s
C=~/harju_c1
RR=$B/runs_ref
mkdir -p $RR
k=0
header() { cat <<EOS
#!/bin/bash
#SBATCH -J c1r_$1
#SBATCH -p Short
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --time=12:00:00
#SBATCH -o $RR/$1/slurm.out
export PATH=/usr/local/bin:/usr/bin:/bin:\$PATH
cd $RR/$1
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
build() { (cd $1/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent); }
for s in s2 s3; do
  n=gdna_30__sep_$s; R=$RR/$n; rm -rf "$R"; mkdir -p "$R"
  ln -s $B/inputs/input_gdna_30_sep $R/Input; ln -s $C/c1_inputs/warm30 $R/warm
  C1_SEP_LR=0.5 python3 $C/c1_make.py $R 30 30 159 20000000 1000000000 0.05 yes const > $R/make.log
  build $R
  { header $n; guard $n; } > $R/job.sh
  j1=$(sbatch --parsable --begin=now+$((k * 60)) $R/job.sh); k=$((k + 1)); echo "submitted $j1 $n"

  n2=gdna_30__sepcont_$s; R2=$RR/$n2; rm -rf "$R2"; mkdir -p "$R2"
  ln -s $B/inputs/input_gdna_30_sep $R2/Input; ln -s $C/c1_inputs/warm30 $R2/warm
  C1_SEP_LR=0.5 python3 $C/c1_make.py $R2 30 30 79 20000000 10000000 0.05 yes const init 159 > $R2/make.log
  build $R2
  { header $n2; echo "ln -sfn \$(ls -d $R/2026-*) $R2/init"; guard $n2; } > $R2/job.sh
  j2=$(sbatch --parsable --dependency=afterok:$j1 $R2/job.sh); echo "submitted $j2 $n2 (after $j1)"

  n3=theirs_30__ref_$s; R3=$RR/$n3; rm -rf "$R3"; mkdir -p "$R3"
  ln -s $C/c1_inputs/input_theirs_30 $R3/Input; ln -s $C/c1_inputs/warm30 $R3/warm
  python3 $C/c1_make.py $R3 30 30 80 4000000 1000000000 0.05 no sqrt > $R3/make.log
  build $R3
  { header $n3; guard $n3; } > $R3/job.sh
  j3=$(sbatch --parsable --begin=now+$((k * 60)) $R3/job.sh); k=$((k + 1)); echo "submitted $j3 $n3"
done
squeue -u $USER -o "%.8i %.26j %.8T %.10M %R" | grep -E "c1r_|JOBID"
