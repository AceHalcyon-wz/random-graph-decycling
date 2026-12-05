#!/bin/bash
cd "D:/Users/15272/Desktop/AI4MATH" || exit 1
export PYTHONIOENCODING=utf-8
pwd
C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1624a_far.py 42 400 880442 logs/r1624a_far42c.json 4 800 > logs/r1624a_far42c.log 2>&1 &
C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1624a_far.py 42 400 880443 logs/r1624a_far42d.json 4 800 > logs/r1624a_far42d.log 2>&1 &
C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1624a_far.py 42 400 880444 logs/r1624a_far42e.json 4 800 > logs/r1624a_far42e.log 2>&1 &
C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1624a_far.py 45 160 880545 logs/r1624a_far45b.json 4 800 > logs/r1624a_far45b.log 2>&1 &
C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1624a_far.py 45 160 880546 logs/r1624a_far45c.json 4 800 > logs/r1624a_far45c.log 2>&1 &
C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1624a_far.py 45 160 880547 logs/r1624a_far45d.json 4 800 > logs/r1624a_far45d.log 2>&1 &
C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1624a_far.py 48 40 880648 logs/r1624a_far48.json 4 800 > logs/r1624a_far48.log 2>&1 &
C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe research/r1624a_far.py 48 40 880649 logs/r1624a_far48b.json 4 800 > logs/r1624a_far48b.log 2>&1 &
wait
echo ALL_DONE
date
