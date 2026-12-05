# -*- coding: utf-8 -*-
# r1624f_heavy.py : tail diagnostics for the far-n ambient/ratio_an estimators.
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
rng = np.random.default_rng(4242)
for n in (30, 33, 36, 39, 42):
    if n not in rows: continue
    r = rows[n]; N = np.array(r["pg"]["N"], float); cnt = np.array(r["pg"]["cnt"], float); mat = np.array(r["pg"]["mat"], float)
    G = len(N); EX = N.mean()
    exc = (N ** 2).mean() / EX ** 2 - 1.0
    # per-graph relative weight of N^2
    wsq = N ** 2 / (N ** 2).sum()
    idx = np.argsort(-wsq)
    top1 = wsq[idx[0]]; top5 = wsq[idx[:5]].sum()
    # bootstrap
    bs = np.empty(2000)
    for b in range(2000):
        k = rng.integers(0, G, G)
        bs[b] = (N[k] ** 2).mean() / N[k].mean() ** 2 - 1.0
    # trimmed estimators: drop top-1%, top-5 graphs
    def trimmed(m):
        k = np.argsort(-wsq)[m:]
        return (N[k] ** 2).mean() / N[k].mean() ** 2 - 1.0
    # ratio_an
    Na = cnt[:, 2]; ra = mat[:, 2, 2].mean() / Na.mean() ** 2
    bs2 = np.empty(2000)
    for b in range(2000):
        k = rng.integers(0, G, G)
        bs2[b] = mat[k, 2, 2].mean() / Na[k].mean() ** 2
    print("n=%2d G=%4d  excess=%.5f  bootSE=%.5f  jkSE=%.5f  top1 N^2 share=%.3f top5=%.3f  Nmax/N=%.2f  N q99/N=%.2f"
          % (n, G, exc, bs.std(ddof=1), r["se"], top1, top5, N.max() / EX, np.quantile(N, 0.99) / EX))
    print("        trim1pct=%.5f trim5=%.5f trim20=%.5f | ratio_an=%.4f boot=%.4f (sqrtn const %.3f)"
          % (trimmed(int(0.01 * G)), trimmed(5), trimmed(20), ra, bs2.std(ddof=1), (ra - 1) * math.sqrt(n)))
