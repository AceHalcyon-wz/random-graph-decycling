#!/usr/bin/env bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
# n=54 : 16 procs x 2 graphs
for i in $(seq 1 16); do
  S=$((8809540+i))
  $PY research/r1627b_mode_d.py 54 2 $S logs/r1627b_d4_n54s$i.json 4 > logs/r1629_n54s$i.log 2>&1 &
done
wait
echo N54DONE
# n=57 : 16 procs x 1 graph
for i in $(seq 1 16); do
  S=$((8809570+i))
  $PY research/r1627b_mode_d.py 57 1 $S logs/r1627b_d4_n57s$i.json 4 > logs/r1629_n57s$i.log 2>&1 &
done
wait
echo N57DONE
