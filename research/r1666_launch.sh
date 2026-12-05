#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
set -u
run(){ d=$1; n=$2; G=$3; seed=$4; echo "START d=$d n=$n G=$G"; $PY research/r1666_fifth.py $d $n $G $seed logs/r1666_d${d}_n${n}.json; }
run 4 12 400 791012
run 4 15 300 791015
run 4 18 200 791018
run 4 21 100 791021
run 4 24 40 791024
run 3 12 400 791312
run 3 16 250 791316
run 3 20 150 791320
echo ALLDONE
