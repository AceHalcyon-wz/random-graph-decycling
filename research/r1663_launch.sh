#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
set -u
run(){ d=$1; n=$2; G=$3; seed=$4; echo "START d=$d n=$n G=$G"; $PY research/r1663_fourth.py $d $n $G $seed logs/r1663_d${d}_n${n}.json; }
run 4 12 400 781012
run 4 15 300 781015
run 4 18 200 781018
run 4 21 120 781021
run 4 24 50 781024
run 3 12 400 781312
run 3 16 300 781316
run 3 20 200 781320
run 3 24 80 781324
echo ALLDONE
