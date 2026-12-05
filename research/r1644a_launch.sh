#!/usr/bin/env bash
# r1644a_launch.sh : swap-trajectory intervention, d=4 far end (n=48,51)
cd /d/Users/15272/Desktop/AI4MATH || exit 1
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
PROCS=16
run_seg () {
  local N=$1 TOT=$2 ST=$3
  local PER=$(( (TOT + PROCS - 1) / PROCS ))
  for i in $(seq 0 $((PROCS-1))); do
    local S=$((8920000 + N*1000 + i))
    local O="logs/r1644a_d4_n${N}s${i}.json"
    ( $PY research/r1639a_swapint.py $N $PER $S "$O" 4 $ST > "logs/r1644a_d4_n${N}s${i}.log" 2>&1 ; echo "PROC n=$N i=$i DONE $(date)" >> logs/r1644a_launch.log ) &
  done
  wait
}
run_seg 48 64 8
run_seg 51 48 8
echo "ALLDONE $(date)" >> logs/r1644a_launch.log
