#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1626g_mode.py 24 2000 990024 logs/r1626g_n24.json >> logs/r1626g.log 2>&1
$PY research/r1626g_mode.py 30 1000 990030 logs/r1626g_n30.json >> logs/r1626g.log 2>&1
$PY research/r1626g_mode.py 36 400 990036 logs/r1626g_n36.json >> logs/r1626g.log 2>&1
$PY research/r1626g_mode.py 42 200 990042 logs/r1626g_n42.json >> logs/r1626g.log 2>&1
$PY research/r1626g_mode.py 48 100 990048 logs/r1626g_n48.json >> logs/r1626g.log 2>&1
echo MODE_DONE; date
