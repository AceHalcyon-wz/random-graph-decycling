#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1624a_far.py 36 12 880336 logs/r1624a_far36d3.json 3 800 > logs/r1624a_far36d3.log 2>&1 &
$PY research/r1624a_far.py 36 12 8803361 logs/r1624a_far36d3b.json 3 800 > logs/r1624a_far36d3b.log 2>&1 &
$PY research/r1624a_far.py 40 4 880340 logs/r1624a_far40d3.json 3 800 > logs/r1624a_far40d3.log 2>&1 &
$PY research/r1624a_far.py 40 4 8803401 logs/r1624a_far40d3b.json 3 800 > logs/r1624a_far40d3b.log 2>&1 &
wait
echo ALL_DONE
date
