#!/bin/bash
# Seed replicates of the ori-separation test (declared in docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md before
# submission). Same configuration as submit_septest.sh; only the seed changes. The authors' code seeds thread i with
# time(0)+i, so each job takes a lock (atomic mkdir), waits until >= 45 s after the previous logged start, logs its
# start epoch to ~/harju_c1s/seedlog.txt and launches. Writes only under ~/harju_c1s.
export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
B=~/harju_c1s
C=~/harju_c1
k=0
mk() { # name input warmtag forktable
  local name=$1 input=$2 wt=$3 table=$4
  R=$B/runs/$name; rm -rf "$R"; mkdir -p "$R"
  ln -s "$input" $R/Input
  ln -s $B/warm30_$wt $R/warm
  python3 $C/c1_make.py $R 30 30 159 20000000 1000000000 0.05 $table const > $R/make.log
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
  cat > $R/job.sh <<EOS
#!/bin/bash
#SBATCH -J c1s_$name
#SBATCH -p Short
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --time=12:00:00
#SBATCH -o $R/slurm.out
export PATH=/usr/local/bin:/usr/bin:/bin:\$PATH
cd $R
until mkdir $B/seedlock 2>/dev/null; do sleep 2; done
while true; do
  now=\$(date +%s); last=\$(tail -n 1 $B/seedlog.txt 2>/dev/null | awk '{print \$1}'); last=\${last:-0}
  [ \$((now - last)) -ge 45 ] && break
  sleep 5
done
echo "\$(date +%s) $name \$(hostname)" >> $B/seedlog.txt
(sleep 3; rmdir $B/seedlock) &
./build/chrom_maxent > run.log 2>&1
EOS
  sbatch --begin=now+$((k * 60)) $R/job.sh
  k=$((k + 1))
}
for s in s2 s3; do
  mk gdna_30__sep0_$s   $B/inputs/input_gdna_30_sep        sep0 yes
  mk gdna_30__seph_$s   $B/inputs/input_gdna_30_sep        seph yes
  mk theirs_30__sep0_$s $C/c1_inputs/input_theirs_30_sep   sep0 no
done
squeue -u $USER -o "%.8i %.24j %.8T %.10M %R" | grep -E "c1s_|JOBID"
