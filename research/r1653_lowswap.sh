#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
PROCS=8; STEPS=20
seg(){ d=$1; n=$2; TOT=$3; PER=$(( (TOT + PROCS - 1) / PROCS ));
  for i in $(seq 0 $((PROCS-1))); do
    seed=$((8950000 + n*1000 + i))
    ( $PY research/r1639a_swapint.py $n $PER $seed logs/r1653_d${d}_n${n}s${i}.json $d $STEPS > logs/r1653_d${d}_n${n}s${i}.log 2>&1; echo "PROC d=$d n=$n i=$i DONE" ) &
  done
  wait; echo "SEG d=$d n=$n DONE"
 }
seg 4 12 400
seg 4 15 400
seg 4 18 300
seg 3 12 400
seg 3 16 300
echo ALLDONE $(date)
