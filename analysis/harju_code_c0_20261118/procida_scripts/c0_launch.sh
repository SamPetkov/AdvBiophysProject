export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
cd ~/harju_c0
mkdir -p Input_nosep/crescentus_separations_3
cp Input/processed_30min.txt Input_nosep/
printf "lin_length 292\nlength 22\n" > Input_nosep/crescentus_separations_3/crescentus_separations_3_stage_30.txt
for v in sep nosep; do
  R=~/harju_c0/run30_$v; rm -rf $R; mkdir -p $R
  if [ $v = sep ]; then ln -s ~/harju_c0/Input $R/Input; else ln -s ~/harju_c0/Input_nosep $R/Input; fi
  ln -s ~/harju_c0/converged30 $R/converged30
  python3 c0_make.py $R 16 23 20000000 200000000 0 > /dev/null
  (cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
  (cd $R && nohup ./build/chrom_maxent > run.log 2>&1 &)
done
sleep 2; ps -eo pid,etime,nlwp,args | grep chrom_maxent | grep -v grep
