# -*- coding: utf-8 -*-
import json, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
for f in ("logs/r1624a_far45.json", "logs/r1624a_far27.json", "logs/r1624a_far42b.json"):
    try: d = json.load(open(f, encoding="utf-8"))
    except Exception as e:
        print(f, "ERR", e); continue
    r = d[0]
    cnt = np.array(r["pg"]["cnt"], float); mat = np.array(r["pg"]["mat"], float); N = np.array(r["pg"]["N"], float)
    print("==", f, "n=", r["n"], "G=", r["G"], "EX=", r["EX"], "EX_s=", r["EX_s"], "exact_cap=", r.get("exact_cap"), "swaps=", r.get("swaps"))
    print("  N[:4]", N[:4], " cnt[:4]", cnt[:4].tolist())
    print("  mat[0,0][:4]", mat[:4, 0, 0], " cnt0^2[:4]", (cnt[:4, 0] ** 2))
    print("  sums: N=", N.sum(), " cnt.sum(1)=", cnt.sum(1)[:4], " |  mat0,0 sum vs sum cnt0^2:", mat[:,0,0].sum(), (cnt[:,0]**2).sum())
    print("  excess via cnt^2:", (cnt[:,0]**2).mean()/cnt[:,0].mean()**2 - 1, " via mat00:", mat[:,0,0].mean()/cnt[:,0].mean()**2 - 1)
    print("  keys:", sorted(r.keys()))
