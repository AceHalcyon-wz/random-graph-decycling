#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1624a_far.py 51 24 880751 logs/r1624a_far51.json 4 800 > logs/r1624a_far51.log 2>&1 &
$PY research/r1624a_far.py 51 24 880752 logs/r1624a_far51b.json 4 800 > logs/r1624a_far51b.log 2>&1 &
$PY research/r1624a_far.py 54 8 880854 logs/r1624a_far54.json 4 800 > logs/r1624a_far54.log 2>&1 &
$PY research/r1624a_far.py 54 8 880855 logs/r1624a_far54b.json 4 800 > logs/r1624a_far54b.log 2>&1 &
wait
echo ALL_DONE
date
