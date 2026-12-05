#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
N=30; TOT=512; STEPS=40; PROCS=16
PER=$(( (TOT + PROCS - 1) / PROCS ))
for i in $(seq 0 $((PROCS-1))); do
  SEED=$(( 8890000 + i ))
  $PY research/r1639a_swapint.py $N $PER $SEED logs/r1640f_d4_n30s${i}.json 4 $STEPS > logs/r1640f_n30s${i}.log 2>&1 &
done
wait
echo "ALLDONE $(date)"
