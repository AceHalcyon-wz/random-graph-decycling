#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
set -e
$PY research/r1626h_lean.py 51 20 770051 logs/r1624a_far51lean0.json 4 800 >> logs/r1624a_far51lean.log 2>&1 &
$PY research/r1626h_lean.py 51 20 770052 logs/r1624a_far51lean1.json 4 800 >> logs/r1624a_far51lean.log 2>&1 &
$PY research/r1626h_lean.py 51 20 770053 logs/r1624a_far51lean2.json 4 800 >> logs/r1624a_far51lean.log 2>&1 &
$PY research/r1626h_lean.py 51 20 770054 logs/r1624a_far51lean3.json 4 800 >> logs/r1624a_far51lean.log 2>&1 &
$PY research/r1626h_lean.py 51 20 770055 logs/r1624a_far51lean4.json 4 800 >> logs/r1624a_far51lean.log 2>&1 &
$PY research/r1626h_lean.py 51 20 770056 logs/r1624a_far51lean5.json 4 800 >> logs/r1624a_far51lean.log 2>&1 &
$PY research/r1626h_lean.py 51 20 770057 logs/r1624a_far51lean6.json 4 800 >> logs/r1624a_far51lean.log 2>&1 &
$PY research/r1626h_lean.py 51 20 770058 logs/r1624a_far51lean7.json 4 800 >> logs/r1624a_far51lean.log 2>&1 &
wait
echo "n=51 series done"; date
$PY research/r1626h_lean.py 54 16 770054 logs/r1624a_far54lean0.json 4 800 >> logs/r1624a_far54lean.log 2>&1 &
$PY research/r1626h_lean.py 54 16 770055 logs/r1624a_far54lean1.json 4 800 >> logs/r1624a_far54lean.log 2>&1 &
$PY research/r1626h_lean.py 54 16 770056 logs/r1624a_far54lean2.json 4 800 >> logs/r1624a_far54lean.log 2>&1 &
$PY research/r1626h_lean.py 54 16 770057 logs/r1624a_far54lean3.json 4 800 >> logs/r1624a_far54lean.log 2>&1 &
$PY research/r1626h_lean.py 54 16 770058 logs/r1624a_far54lean4.json 4 800 >> logs/r1624a_far54lean.log 2>&1 &
$PY research/r1626h_lean.py 54 16 770059 logs/r1624a_far54lean5.json 4 800 >> logs/r1624a_far54lean.log 2>&1 &
$PY research/r1626h_lean.py 54 16 770060 logs/r1624a_far54lean6.json 4 800 >> logs/r1624a_far54lean.log 2>&1 &
$PY research/r1626h_lean.py 54 16 770061 logs/r1624a_far54lean7.json 4 800 >> logs/r1624a_far54lean.log 2>&1 &
wait
echo "n=54 series done"; date
$PY research/r1626h_lean.py 57 8 770057 logs/r1624a_far57lean0.json 4 800 >> logs/r1624a_far57lean.log 2>&1 &
$PY research/r1626h_lean.py 57 8 770058 logs/r1624a_far57lean1.json 4 800 >> logs/r1624a_far57lean.log 2>&1 &
$PY research/r1626h_lean.py 57 8 770059 logs/r1624a_far57lean2.json 4 800 >> logs/r1624a_far57lean.log 2>&1 &
$PY research/r1626h_lean.py 57 8 770060 logs/r1624a_far57lean3.json 4 800 >> logs/r1624a_far57lean.log 2>&1 &
$PY research/r1626h_lean.py 57 8 770061 logs/r1624a_far57lean4.json 4 800 >> logs/r1624a_far57lean.log 2>&1 &
$PY research/r1626h_lean.py 57 8 770062 logs/r1624a_far57lean5.json 4 800 >> logs/r1624a_far57lean.log 2>&1 &
$PY research/r1626h_lean.py 57 8 770063 logs/r1624a_far57lean6.json 4 800 >> logs/r1624a_far57lean.log 2>&1 &
$PY research/r1626h_lean.py 57 8 770064 logs/r1624a_far57lean7.json 4 800 >> logs/r1624a_far57lean.log 2>&1 &
wait
echo "n=57 series done"; date
echo LEAN_DONE; date
