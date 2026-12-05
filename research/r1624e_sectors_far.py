# -*- coding: utf-8 -*-
# r1624e_sectors_far.py : exact 3-sector decomposition of the AMBIENT excess at far n (own / cross terms).
import json, sys, glob, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
rows = {}
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r.get("G", 0) < 100 or r["d"] != 4: continue
        if r["n"] not in rows or r["G"] > rows[r["n"]]["G"]: rows[r["n"]] = r
print("%3s %6s %8s %8s %8s %8s | %8s %8s %8s | %8s %8s %8s | %8s" % ("n","G","exc","f_c1","f_pfm","f_an","own_c1","own_pfm","own_an","cr12","cr13","cr23","closure"))
for n in sorted(rows):
    r = rows[n]; EX = r["EX"]; M = np.array(r["M"], float); EXs = np.array(r["EX_s"], float)
    f = EXs / EX
    exc = r["ratio"] - 1.0
    own = [M[i, i] - f[i] ** 2 for i in range(3)]
    cr = [2 * (M[i, j] - f[i] * f[j]) for i, j in ((0, 1), (0, 2), (1, 2))]
    tot = sum(own) + sum(cr)
    ratio_s = [M[i, i] / f[i] ** 2 for i in range(3)]
    Rst = [(M[i,j]/f[i]/f[j]) if f[i]*f[j] > 0 else 0 for i,j in ((0,1),(0,2),(1,2))]
    print("%3d %6d %8.5f %8.4f %8.4f %8.4f | %+8.5f %+8.5f %+8.5f | %+8.5f %+8.5f %+8.5f | %.1e" %
          (n, r["G"], exc, f[0], f[1], f[2], own[0], own[1], own[2], cr[0], cr[1], cr[2], tot - exc))
    print("       ratio_s: c1=%.4f pfm=%.4f an=%.4f | R12=%.3f R13=%.3f R23=%.3f | (ratio_an-1)*sqrt(n)=%.3f  f_an^2*(ratio_an-1)=%.5f"
          % (ratio_s[0], ratio_s[1], ratio_s[2], Rst[0], Rst[1], Rst[2], (ratio_s[2]-1)*math.sqrt(n), f[2]**2*(ratio_s[2]-1)))
    if n >= 30:
        print("       anom own / exc = %.3f  cross13/exc = %.3f" % (own[2]/exc, cr[1]/exc))
