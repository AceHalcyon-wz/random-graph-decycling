# -*- coding: utf-8 -*-
# r1624d_scatter.py : calibrate the jackknife/batch-means SE against true seed-to-seed scatter.
import json, sys, glob, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
rows = {}
for path in sorted(glob.glob("logs/r1624a_scat_*.json")):
    for r in json.load(open(path, encoding="utf-8")):
        rows.setdefault((r["n"], path), r)
by_n = {}
for (n, path), r in sorted(rows.items()):
    by_n.setdefault(n, []).append(r)

def stat(r):
    N = np.array(r["pg"]["N"], float); cnt = np.array(r["pg"]["cnt"], float); mat = np.array(r["pg"]["mat"], float)
    N1 = cnt[:, 0]
    exc = (N ** 2).mean() / N.mean() ** 2 - 1.0
    exc1 = mat[:, 0, 0].mean() / N1.mean() ** 2 - 1.0
    G = len(N)
    def jk(fn):
        vals = np.array([fn(np.arange(G) != t) for t in range(G)])
        return float(np.sqrt((G - 1) / G * ((vals - vals.mean()) ** 2).sum()))
    sei = jk(lambda k: (N[k] ** 2).mean() / N[k].mean() ** 2 - 1.0)
    # batch means nb=8
    nb = 8; e = np.linspace(0, G, nb + 1).astype(int)
    vals = np.array([(N[e[i]:e[i+1]] ** 2).mean() / N[e[i]:e[i+1]].mean() ** 2 - 1.0 for i in range(nb)])
    seb = float(vals.std(ddof=1) / math.sqrt(nb))
    return exc, exc1, r["G"], sei, seb, r["EX"]

for n in sorted(by_n):
    rs = by_n[n]
    print("n=%d  runs=%d  G per run=%s" % (n, len(rs), sorted({r["G"] for r in rs})))
    E = []; E1 = []
    for r in rs:
        exc, exc1, G, sei, seb, EX = stat(r)
        E.append(exc); E1.append(exc1)
        print("   G=%4d EX=%8.2f excess=%.5f  exc1=%.5f  jkSE=%.5f btSE=%.5f" % (G, EX, exc, exc1, sei, seb))
    E = np.array(E); E1 = np.array(E1)
    print("   scatter over runs: mean excess=%.5f  sd=%.5f  sdom=%.5f   (jk-implied se of mean ~%.5f)"
          % (E.mean(), E.std(ddof=1), E.std(ddof=1) / math.sqrt(len(E)), float(np.mean([stat(r)[3] for r in rs]) / math.sqrt(len(E)))))
    print("   scatter exc1: mean=%.5f sd=%.5f sdom=%.5f" % (E1.mean(), E1.std(ddof=1), E1.std(ddof=1) / math.sqrt(len(E1))))
