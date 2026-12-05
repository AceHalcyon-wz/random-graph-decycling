#!/usr/bin/env bash
# r1645b_launch.sh : d=3 far end, reduced steps (cost-calibrated: n=32 ~16 s/scan)
cd /d/Users/15272/Desktop/AI4MATH || exit 1
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
PROCS=16
run_seg () {
  local N=$1 TOT=$2 ST=$3
  local PER=$(( (TOT + PROCS - 1) / PROCS ))
  for i in $(seq 0 $((PROCS-1))); do
    local S=$((8935000 + N*1000 + i))
    local O="logs/r1645b_d3_n${N}s${i}.json"
    ( $PY research/r1639a_swapint.py $N $PER $S "$O" 3 $ST > "logs/r1645b_d3_n${N}s${i}.log" 2>&1 ; echo "PROC n=$N i=$i DONE $(date)" >> logs/r1645b_launch.log ) &
  done
  wait
}
run_seg 32 128 6
run_seg 36 48 4
echo "ALLDONE $(date)" >> logs/r1645b_launch.log
