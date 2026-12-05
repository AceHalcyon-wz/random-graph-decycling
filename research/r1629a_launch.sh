#!/usr/bin/env bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
for i in 1 2 3 4 5 6 7 8; do
  S=$((8809450+i))
  $PY research/r1627b_mode_d.py 45 40 $S logs/r1627b_d4_n45s$i.json 4 > logs/r1629_n45s$i.log 2>&1 &
done
for i in 1 2 3 4 5 6 7 8; do
  S=$((8809510+i))
  $PY research/r1627b_mode_d.py 51 6 $S logs/r1627b_d4_n51t$i.json 4 > logs/r1629_n51t$i.log 2>&1 &
done
wait
echo ALLDONE
