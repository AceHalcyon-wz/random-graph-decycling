#!/bin/bash
cd /d/Users/15272/Desktop/AI4MATH
PY="C:/Users/15272/AppData/Local/Programs/Python/Python313/python.exe"
$PY research/r1626g_mode.py 42 600 990242 logs/r1626g_n42b.json >> logs/r1626g.log 2>&1
$PY research/r1626g_mode.py 48 300 990348 logs/r1626g_n48b.json >> logs/r1626g.log 2>&1
echo MODE_EXT_DONE; date
