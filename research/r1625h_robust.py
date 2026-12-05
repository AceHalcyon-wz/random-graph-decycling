# -*- coding: utf-8 -*-
# r1625h_robust.py : trim/median robustness of the three sector ratios (exact per-graph counts)
#   ratio_s = E[X_s^2]/E[X_s]^2 ; C_s = (ratio_s - 1)*sqrt(n).  Trimming by X_anom^2 weight.
import json, glob, sys, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

runs = []
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r.get("G", 0) < 30 or r["d"] != 4: continue
        runs.append(r)
by = {}
for r in runs: by.setdefault(r["n"], []).append(r)

def ratio(x):
    m = x.mean()
    return float((x ** 2).mean() / m ** 2) if m > 0 else float("nan")

def quant(c, idx):
    N = c[idx].sum(axis=1)
    return dict(raw=ratio(N), c1=ratio(c[idx, 0]), pf=ratio(N - c[idx, 2]), an=ratio(c[idx, 2]),
                f_an=float(c[idx, 2].mean() / N.mean()))

print("=== const C = (ratio-1)*sqrt(n) : full sample / trims (weight = X_anom^2) / 10-batch median ===")
print("%3s %6s %8s | %-22s | %-22s | %-22s" % ("n","G","f_an","raw","c1","anom"))
for n in sorted(by):
    c = np.concatenate([np.array(r["pg"]["cnt"], float) for r in by[n]])
    G = len(c); an = c[:, 2]
    order = np.argsort(-(an ** 2))
    variants = [("full", np.arange(G))]
    for pct in (1, 5, 10, 20):
        variants.append(("tr%d" % pct, order[int(G * pct / 100):]))
    nb = 10
    chunks = [np.arange(i * G // nb, (i + 1) * G // nb) for i in range(nb)]
    variants.append(("med", chunks))
    out = {}
    row = {}
    for name, idx in variants:
        if name == "med":
            vals = {k: float(np.median([quant(c, ch)[k] for ch in idx if len(ch) > 3])) for k in ("raw", "c1", "pf", "an")}
        else:
            vals = quant(c, idx)
        out[name] = vals
    sn = math.sqrt(n)
    def fmt(v): return " ".join("%5.3f" % ((v[k] - 1) * sn) for k in ("raw", "c1", "an"))
    print("%3d %6d %8.4f | %-22s | %-22s | %-22s" % (n, G, out["full"]["f_an"], fmt(out["full"]), fmt(out["med"]), fmt(out["tr5"])))
    json.dump({k: {kk: float(vv) for kk, vv in v.items()} for k, v in out.items()}, open("logs/r1625h_n%02d.json" % n, "w"), indent=1)
print()
print("legend: each cell = (ratio-1)*sqrt(n) triples (raw, c1, anom); columns = full, 10-batch median, trim-top5%")
