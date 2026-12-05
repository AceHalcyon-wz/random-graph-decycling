# -*- coding: utf-8 -*-
# r1625e_jack.py : tail influence / trimmed excess for each n (is the n>=42 elevation carried by a few jackpot graphs?).
import json, sys, glob, math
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

def excN(N): return float((N ** 2).mean() / N.mean() ** 2 - 1.0)
def exc_from(N, cnt):
    # c1-sector excess from per-graph counts
    return float((cnt ** 2).mean() / cnt.mean() ** 2 - 1.0)

print("%3s %5s %9s %9s %9s %9s %9s %9s %8s %8s" % ("n", "G", "exc_all", "trim1", "trim2", "trim5", "trim10", "med10", "top1frac", "top3frac"))
out = {}
for n in sorted(by):
    N = np.concatenate([np.array(r["pg"]["N"], float) for r in by[n]])
    C1 = np.concatenate([np.array(r["pg"]["cnt"], float)[:, 0] for r in by[n]])
    G = len(N); w = N ** 2
    order = np.argsort(-w)
    trims = {}
    for k in (1, 2, 5, 10):
        keep = np.sort(order[k:])
        trims[k] = excN(N[keep])
    # median of 10 contiguous batches (order = sampling order per run, concatenated)
    e = np.linspace(0, G, 11).astype(int)
    med = float(np.median([excN(N[e[i]:e[i + 1]]) for i in range(10)]))
    top1 = float(w[order[0]] / w.sum()); top3 = float(w[order[:3]].sum() / w.sum())
    out[n] = dict(G=G, exc=excN(N), trims=trims, med=med, top1=top1, top3=top3,
                  exc_c1=exc_from(N, C1), trims_c1={k: exc_from(N[np.sort(order[k:])], C1[np.sort(order[k:])]) for k in (1, 2, 5, 10)})
    print("%3d %5d %+9.5f %+9.5f %+9.5f %+9.5f %+9.5f %+9.5f %8.4f %8.4f" % (
        n, G, out[n]["exc"], trims[1], trims[2], trims[5], trims[10], med, top1, top3))
json.dump({str(k): v for k, v in out.items()}, open("logs/r1625e_jack.json", "w"), indent=1)

print()
print("=== c1-sector: full vs trimmed (does the elevation live in the second moment's tail?) ===")
for n in sorted(out):
    o = out[n]
    print("n=%2d  exc_c1=%.5f  trim1=%.5f  trim5=%.5f  trim10=%.5f   C1=%.4f -> trim1 %.4f" % (
        n, o["exc_c1"], o["trims_c1"][1], o["trims_c1"][5], o["trims_c1"][10], o["exc_c1"] * math.sqrt(n), o["trims_c1"][1] * math.sqrt(n)))
