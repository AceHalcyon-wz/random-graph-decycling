set -e
PROCS=8
D=4
for N in 27 33 39 42; do
  TOT=400; SEED=$((898000 + N * 1000)); PER=$(( (TOT + PROCS - 1) / PROCS ))
  for i in $(seq 0 $((PROCS-1))); do
    PYTHONIOENCODING=utf-8 C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1698_coords2.py $N $PER $((SEED+i)) logs/r1702_N${N}_s$i.json $D > logs/r1702_N${N}_s$i.log 2>&1 &
  done
  wait
  echo N$N DONE
done
echo ALLDONE