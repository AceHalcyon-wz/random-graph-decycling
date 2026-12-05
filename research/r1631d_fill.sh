#!/usr/bin/env bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
run_n () {
  N=$1; TOT=$2; NP=$3
  PER=$(( (TOT + NP - 1) / NP ))
  for i in $(seq 1 $NP); do
    S=$((8820000 + N*100 + i))
    $PY research/r1631a_lean.py $N $PER $S logs/r1631b_d4_n${N}s${i}.json 4 > logs/r1631b_n${N}s${i}.log 2>&1 &
  done
  wait
  echo "N$N DONE"
}
run_n 21 6000 16
run_n 27 4000 16
run_n 33 1200 16
run_n 39 600 16
echo ALLDONE
