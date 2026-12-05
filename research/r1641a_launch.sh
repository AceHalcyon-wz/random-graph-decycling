#!/usr/bin/env bash
# r1641a_launch.sh : swap-trajectory intervention, d=3 (mirror of r1639b for d=4)
cd /d/Users/15272/Desktop/AI4MATH || exit 1
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
PROCS=16
run_seg () {
  local N=$1 TOT=$2 ST=$3
  local PER=$(( (TOT + PROCS - 1) / PROCS ))
  for i in $(seq 0 $((PROCS-1))); do
    local S=$((8910000 + N*1000 + i))
    local O="logs/r1641a_d3_n${N}s${i}.json"
    ( $PY research/r1639a_swapint.py $N $PER $S "$O" 3 $ST > "logs/r1641a_d3_n${N}s${i}.log" 2>&1 ; echo "PROC n=$N i=$i DONE $(date)" >> logs/r1641a_launch.log ) &
  done
  wait
}
run_seg 16 512 20
run_seg 20 384 20
run_seg 24 256 20
run_seg 28 128 20
echo "ALLDONE $(date)" >> logs/r1641a_launch.log
