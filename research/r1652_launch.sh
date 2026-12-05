#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
set -u
run(){ d=$1; n=$2; G=$3; seed=$4; echo "START d=$d n=$n G=$G"; $PY research/r1652_m3ext.py $d $n $G $seed logs/r1652_d${d}_n${n}.json; }
run 4 12 600 771012
run 4 15 400 771015
run 4 18 300 771018
run 4 21 150 771021
run 4 24 60 771024
run 3 12 600 771312
run 3 16 400 771316
run 3 20 300 771320
run 3 24 100 771324
echo ALLDONE
