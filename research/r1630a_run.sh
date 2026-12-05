#!/usr/bin/env bash
cd /d/Users/15272/Desktop/AI4MATH
PY=C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe
$PY research/r1629a_geo.py > logs/r1630_geo.log 2>&1
echo GEODONE
$PY research/r1629b_fits.py > logs/r1630_fits.log 2>&1
echo FITSDONE
$PY research/r1630_pred.py > logs/r1630_pred.log 2>&1
echo PREDDONE
