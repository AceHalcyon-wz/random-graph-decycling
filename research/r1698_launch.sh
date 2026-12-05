N=30
D=4
TOT=400
PROCS=8
SEED=8970000
PER=$(( (TOT + PROCS - 1) / PROCS ))
for i in $(seq 0 $((PROCS-1))); do
  PYTHONIOENCODING=utf-8 C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1698_coords2.py $N $PER $((SEED+i)) logs/r1698_N${N}_s$i.json $D > logs/r1698_N${N}_s$i.log 2>&1 &
done
wait
echo ALLDONE