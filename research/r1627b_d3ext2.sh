#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1627b_mode_d.py 32 24 740132 logs/r1627b_d3_n32s3.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 32 24 740133 logs/r1627b_d3_n32s4.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 36 20 740136 logs/r1627b_d3_n36s3.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 36 20 740137 logs/r1627b_d3_n36s4.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 40 4 740140 logs/r1627b_d3_n40s1.json 3 >> logs/r1627b_d3.log 2>&1 &
$PY research/r1627b_mode_d.py 40 4 740141 logs/r1627b_d3_n40s2.json 3 >> logs/r1627b_d3.log 2>&1 &
wait
echo D3_EXT2_DONE; date
