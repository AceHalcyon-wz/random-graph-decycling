#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
run() {
  N=$1; TOT=$2; STEPS=$3; PROCS=16
  PER=$(( (TOT + PROCS - 1) / PROCS ))
  for i in $(seq 0 $((PROCS-1))); do
    SEED=$(( 8880000 + N*100 + i ))
    OUT=logs/r1639a_d4_far_n${N}s${i}.json
    $PY research/r1639a_swapint.py $N $PER $SEED $OUT 4 $STEPS > logs/r1639a_far_n${N}s${i}.log 2>&1 &
  done
  wait
  echo "SEG n=$N DONE $(date)"
}
run 42 128 12
run 45 64 12
echo "ALLDONE $(date)"
