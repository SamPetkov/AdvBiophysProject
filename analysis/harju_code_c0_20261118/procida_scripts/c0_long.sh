export PATH=/usr/local/bin:/usr/bin:/bin:$PATH
set -e
cd ~/harju_c0
R=~/harju_c0/run30_sep_long; rm -rf $R; mkdir -p $R
ln -s ~/harju_c0/Input $R/Input; ln -s ~/harju_c0/converged30 $R/converged30
python3 c0_make.py $R 30 39 20000000 1500000000 0 > /dev/null
(cd $R/build && g++ -std=c++11 -O2 -pthread -I/usr/include/eigen3 main.cpp -o chrom_maxent)
cd $R && setsid nohup ./build/chrom_maxent > run.log 2>&1 < /dev/null &
sleep 3; pgrep -f "build/chrom_maxent" | head; echo launched
