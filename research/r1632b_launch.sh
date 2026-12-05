#!/usr/bin/env bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
run_n () {
  N=$1; TOT=$2; NP=$3
  PER=$(( (TOT + NP - 1) / NP ))
  for i in $(seq 1 $NP); do
    S=$((8830000 + N*100 + i))
    $PY research/r1632a_stats.py $N $PER $S logs/r1632b_d4_n${N}s${i}.json 4 > logs/r1632b_n${N}s${i}.log 2>&1 &
  done
  wait
  echo "N$N DONE"
}
run_n 30 800 16
run_n 36 400 16
run_n 42 200 16
run_n 45 96 16
echo ALLDONE
