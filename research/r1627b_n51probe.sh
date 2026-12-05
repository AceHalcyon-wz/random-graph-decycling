#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1627b_mode_d.py 51 20 992051 logs/r1627b_d4_n51s1.json 4 >> logs/r1627b_d4n51.log 2>&1 &
$PY research/r1627b_mode_d.py 51 20 992052 logs/r1627b_d4_n51s2.json 4 >> logs/r1627b_d4n51.log 2>&1 &
wait
echo N51_PROBE_DONE; date
