#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
# top-up n=48 (currently only G=80)
$PY research/r1624a_far.py 48 40 880848 logs/r1624a_far48c.json 4 800 > logs/r1624a_far48c.log 2>&1 &
$PY research/r1624a_far.py 48 40 880849 logs/r1624a_far48d.json 4 800 > logs/r1624a_far48d.log 2>&1 &
# d=3 far point: n=32 (m=8, beta=1/4)
$PY research/r1624a_far.py 32 24 880332 logs/r1624a_far32d3.json 3 800 > logs/r1624a_far32d3.log 2>&1 &
$PY research/r1624a_far.py 32 24 880333 logs/r1624a_far32d3b.json 3 800 > logs/r1624a_far32d3b.log 2>&1 &
wait
echo ALL_DONE
date
