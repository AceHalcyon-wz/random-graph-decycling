#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1624a_far.py 12 600 880312 logs/r1624a_far12d3.json 3 800 > logs/r1624a_far12d3.log 2>&1 &
$PY research/r1624a_far.py 16 500 880316 logs/r1624a_far16d3.json 3 800 > logs/r1624a_far16d3.log 2>&1 &
$PY research/r1624a_far.py 20 400 880320 logs/r1624a_far20d3.json 3 800 > logs/r1624a_far20d3.log 2>&1 &
$PY research/r1624a_far.py 24 300 880324 logs/r1624a_far24d3.json 3 800 > logs/r1624a_far24d3.log 2>&1 &
$PY research/r1624a_far.py 28 150 880328 logs/r1624a_far28d3.json 3 800 > logs/r1624a_far28d3.log 2>&1 &
wait
echo ALL_DONE
date
