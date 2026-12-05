#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1627b_mode_d.py 32 12 730132 logs/r1627b_d3_n32s1.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 32 12 730133 logs/r1627b_d3_n32s2.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 36 4 730136 logs/r1627b_d3_n36s1.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 36 4 730137 logs/r1627b_d3_n36s2.json 3 >> logs/r1627b_d3.log 2>&1 &
wait
echo D3_EXT_DONE; date
