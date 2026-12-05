# -*- coding: utf-8 -*-
# r1624c_overlap_far.py : overlap-window decomposition of the AMBIENT independent-set excess at beta=1/3, far n.
#   ratio_raw - 1 = sum_s (M_s - w_s), M_s = hist_s/EX^2,  w_s = C(k,s)C(n-k,k-s)/C(n,k)
#   diag window s=k gives (1-p1)/EX ; Corr := excess - diag.  (R1622 machinery, now for the raw family.)
import json, sys, glob, math
from math import comb
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

rows = {}
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    try:
        data = json.load(open(path, encoding="utf-8"))
    except Exception:
        continue
    for r in data:
        if r.get("G", 0) < 100 or r["d"] != 4:
            continue
        key = r["n"]
        if key not in rows or r["G"] > rows[key]["G"]:
            rows[key] = r

out = []
for n in sorted(rows):
    r = rows[n]; k = 2 * n // 3
    if 3 * k != 2 * n:
        continue
    G = r["G"]; EX = r["EX"]; hist = np.array(r["hist"][:n + 1], dtype=float)
    M = hist / G / EX ** 2
    w = np.array([comb(k, s) * comb(n - k, k - s) / comb(n, k) if s >= 2 * k - n and k - s <= n - k else 0.0 for s in range(n + 1)])
    contrib = M - w
    exc = float(contrib.sum()); diag = float(contrib[k]); corr = exc - diag
    print("n=%2d k=%2d G=%5d EX=%9.2f  excess=%+.5f  diag(s=k)=%+.5f  Corr=%+.5f  Corr/exc=%.2f  closure=%.1e"
          % (n, k, G, EX, exc, diag, corr, corr / exc, exc - (r["ratio"] - 1.0)))
    # window sums: t = k-s = 0..k-? ; print t=1..min(8,k) and bulk
    segs = []
    for t in range(1, min(9, k) + 1):
        segs.append((t, float(contrib[k - t])))
    bulk_lo = 2 * k - n
    bulk = float(contrib[bulk_lo:k - 8].sum()) if k - 8 > bulk_lo else 0.0
    print("    t=1..%d windows: %s   bulk(s=%d..%d)=%+.5f" %
          (len(segs), " ".join("%+.4f" % v for _, v in segs), bulk_lo, k - 9, bulk))
    out.append({"n": n, "k": k, "G": G, "EX": EX, "excess": exc, "diag": diag, "Corr": corr,
                "contrib": contrib.tolist(), "M": M.tolist(), "w": w.tolist()})
json.dump(out, open("logs/r1624c_overlap_far.json", "w"), indent=1)
print("saved logs/r1624c_overlap_far.json rows=%d" % len(out))
