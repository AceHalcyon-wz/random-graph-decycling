# -*- coding: utf-8 -*-
# r1625c_lag.py : intra-run autocorrelation of X between consecutive sampled graphs (chain correlation check).
import json, sys, glob, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

runs = []
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r.get("G", 0) < 30 or r["d"] != 4: continue
        r["_src"] = path.split("/")[-1]; runs.append(r)
runs.sort(key=lambda r: (r["n"], r["_src"]))

print("%3s %5s %10s %8s %8s %8s %8s %8s %8s  %s" % ("n", "G", "EX", "rho1", "rho2", "rho5", "rho10", "G_eff", "infl", "file"))
allrows = []
for r in runs:
    N = np.array(r["pg"]["N"], float); G = len(N)
    X = N
    def ac(k):
        a = X[:-k]; b = X[k:]
        return float(np.corrcoef(a, b)[0, 1]) if len(a) > 3 else float("nan")
    r1, r2, r5, r10 = ac(1), ac(2), min(5, G - 2), min(10, G - 2)
    r5 = ac(5) if G > 8 else float("nan"); r10 = ac(10) if G > 14 else float("nan")
    geff = G * (1 - r1) / (1 + r1) if r1 == r1 else float("nan")
    print("%3d %5d %10.1f %+8.3f %+8.3f %+8.3f %+8.3f %8.1f %8.2f  %s" % (
        r["n"], G, N.mean(), r1, r2, r5, r10, geff, G / geff if geff > 0 else float("nan"), r["_src"]))
    allrows.append(dict(n=r["n"], G=G, r1=r1, r2=r2, r5=r5, r10=r10, geff=geff))
json.dump(allrows, open("logs/r1625c_lag.json", "w"), indent=1)

print()
print("=== pooled lag-1 autocorrelation, and chain-correlation-corrected error inflation ===")
by = {}
for row in allrows: by.setdefault(row["n"], []).append(row)
for n in sorted(by):
    ws = np.array([r["G"] for r in by[n]], float); r1 = np.array([r["r1"] for r in by[n]], float)
    m = float((ws * r1).sum() / ws.sum())
    print("n=%2d  runs=%d  G=%4d  mean rho1=%+.3f  implied infl=%.2f  (G_eff=%d)" % (
        n, len(by[n]), int(ws.sum()), m, (1 + m) / (1 - m) if m < 1 else float("nan"), int(ws.sum() * (1 - m) / (1 + m))))
