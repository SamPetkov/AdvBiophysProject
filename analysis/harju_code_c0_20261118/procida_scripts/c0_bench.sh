export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
cd ~/harju_c0
R=~/harju_c0/bench; rm -rf $R; mkdir -p $R; ln -s ~/harju_c0/Input $R/Input; ln -s ~/harju_c0/converged30 $R/converged30
python3 c0_make.py $R 30 0 2000000 1000000 0
cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent 2>&1 | grep -E "error" || true
ls -la chrom_maxent
cd $R && /usr/bin/time -v ./build/chrom_maxent > bench.log 2> bench.time || true
tail -5 bench.log; grep -E "Elapsed|Maximum resident|Percent of CPU" bench.time
ls $R
