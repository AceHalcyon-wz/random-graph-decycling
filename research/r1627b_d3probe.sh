#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1627b_mode_d.py 16 1200 720116 logs/r1627b_d3_n16.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 20 800 720120 logs/r1627b_d3_n20.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 24 600 720124 logs/r1627b_d3_n24.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 28 400 720128 logs/r1627b_d3_n28.json 3 >> logs/r1627b_d3.log 2>&1 &
wait
echo "D3_PROBE_PART1_DONE"; date
$PY research/r1627b_mode_d.py 32 200 720132 logs/r1627b_d3_n32.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 36 60 720136 logs/r1627b_d3_n36.json 3 >> logs/r1627b_d3.log 2>&1 &
wait
echo "D3_PROBE_DONE"; date
