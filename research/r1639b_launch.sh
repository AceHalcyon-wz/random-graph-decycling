#!/usr/bin/env bash
# r1639b_launch.sh : swap-trajectory intervention, d=4
cd /d/Users/15272/Desktop/AI4MATH || exit 1
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
PROCS=16
run_seg () {
  local N=$1 TOT=$2 ST=$3
  local PER=$(( (TOT + PROCS - 1) / PROCS ))
  for i in $(seq 0 $((PROCS-1))); do
    local S=$((8870000 + N*1000 + i))
    local O="logs/r1639a_d4_n${N}s${i}.json"
    ( $PY research/r1639a_swapint.py $N $PER $S "$O" 4 $ST > "logs/r1639a_d4_n${N}s${i}.log" 2>&1 ; echo "PROC n=$N i=$i DONE $(date)" >> logs/r1639b_launch.log ) &
  done
  wait
}
run_seg 24 1024 40
run_seg 30 512 40
run_seg 36 320 40
run_seg 30 64 200
echo "ALLDONE $(date)" >> logs/r1639b_launch.log
