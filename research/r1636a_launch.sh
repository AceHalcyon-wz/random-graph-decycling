#!/usr/bin/env bash
# r1636a_launch.sh : n=54 stats series, 16 procs, G=320 total
cd /d/Users/15272/Desktop/AI4MATH || exit 1
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
N=54
PROCS=16
TOT=320
for i in $(seq 0 $((PROCS-1))); do
  S=$((8865400 + i))
  O="logs/r1636a_d4_n${N}s${i}.json"
  ( $PY research/r1632a_stats.py $N $TOT $S $O 4 > "logs/r1636a_d4_n${N}s${i}.log" 2>&1 ; echo "PROC $i DONE $(date)" >> logs/r1636a_launch.log ) &
done
wait
echo "ALLDONE $(date)" >> logs/r1636a_launch.log