# -*- coding: utf-8 -*-
# r1624p_tailpool.py : pooled tail diagnostics for n=42,45 (pooled over all far*.json runs).
import json, sys, glob, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
runs = {}
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r.get("G", 0) < 100 or r["d"] != 4: continue
        runs.setdefault(r["n"], []).append(r)
rng = np.random.default_rng(99)
out = {}
for n in sorted(runs):
    N = np.concatenate([np.array(r["pg"]["N"], float) for r in runs[n]])
    G = len(N); EX = N.mean()
    exc = (N ** 2).mean() / EX ** 2 - 1.0
    wsq = N ** 2 / (N ** 2).sum(); idx = np.argsort(-wsq)
    top1 = wsq[idx[0]]; top5 = wsq[idx[:5]].sum()
    def trimmed(m):
        k = np.argsort(-wsq)[m:]
        return (N[k] ** 2).mean() / N[k].mean() ** 2 - 1.0
    bs = np.empty(2000)
    for b in range(2000):
        k = rng.integers(0, G, G)
        bs[b] = (N[k] ** 2).mean() / N[k].mean() ** 2 - 1.0
    out[n] = dict(G=G, exc=exc, bootse=float(bs.std(ddof=1)), top1=float(top1), top5=float(top5),
                  trim1=float(trimmed(int(0.01 * G))), trim5=float(trimmed(5)), trim20=float(trimmed(int(0.20 * G))),
                  NmaxN=float(N.max() / EX))
    print("n=%2d G=%5d exc=%.5f bootSE=%.5f top1=%.3f top5=%.3f trim1%%=%.5f trim5=%.5f trim20=%.5f Nmax/EX=%.2f"
          % (n, G, exc, out[n]["bootse"], top1, top5, out[n]["trim1"], out[n]["trim5"], out[n]["trim20"], out[n]["NmaxN"]))
json.dump(out, open("logs/r1624p_tailpool.json", "w"), indent=1)
