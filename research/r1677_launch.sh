#!/bin/bash
cd "/d/Users/15272/Desktop/AI4MATH" || exit 1
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
export PYTHONIOENCODING=utf-8
$PY research/r1677_u5.py 4 15 40 991415 logs/r1677_d4_n15.json &
$PY research/r1677_u5.py 4 18 20 991418 logs/r1677_d4_n18.json &
$PY research/r1677_u5.py 3 16 40 991316 logs/r1677_d3_n16.json &
wait
echo ALLDONE
