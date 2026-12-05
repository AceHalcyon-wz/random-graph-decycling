#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1627b_mode_d.py 48 150 991048 logs/r1627b_d4_n48s1.json 4 >> logs/r1627b_d4n48.log 2>&1 &
$PY research/r1627b_mode_d.py 48 150 991049 logs/r1627b_d4_n48s2.json 4 >> logs/r1627b_d4n48.log 2>&1 &
wait
echo N48_EXTRA_DONE; date
