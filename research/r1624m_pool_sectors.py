# -*- coding: utf-8 -*-
# r1624m_pool_sectors.py : POOLED 3-sector exact decomposition at far n (own / cross, bootstrap SE)
import json, sys, glob, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
runs = {}
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r.get("G", 0) < 100 or r["d"] != 4 or r["n"] > 45: continue
        runs.setdefault(r["n"], []).append(r)
rng = np.random.default_rng(4242)
out = {}
print("%3s %6s %8s | %6s %6s %6s | %8s %8s %8s | %8s %8s %8s | %8s %6s %6s %6s" %
      ("n", "G", "exc", "f_c1", "f_pfm", "f_an", "own_c1", "own_pfm", "own_an", "cr12", "cr13", "cr23", "clos", "r13", "r12", "r23"))
for n in sorted(runs):
    N = np.concatenate([np.array(r["pg"]["N"], float) for r in runs[n]])
    cnt = np.concatenate([np.array(r["pg"]["cnt"], float) for r in runs[n]])
    mat = np.concatenate([np.array(r["pg"]["mat"], float) for r in runs[n]])
    G = len(N)
    def analyze(k):
        E = cnt[k].mean(axis=0); EX = E.sum()
        f = E / EX
        M = np.array([[mat[k, i, j].mean() / EX ** 2 for j in range(3)] for i in range(3)])
        own = np.array([M[i, i] - f[i] ** 2 for i in range(3)])
        cr = np.array([2 * (M[i, j] - f[i] * f[j]) for i, j in ((0, 1), (0, 2), (1, 2))])
        exc = N[k].mean() ** -2 * (N[k] ** 2).mean() - 1.0
        return dict(EX=EX, f=f, M=M, own=own, cr=cr, exc=exc, tot=own.sum() + cr.sum())
    idx = np.arange(G); a = analyze(idx)
    bs = np.empty((600, 11))
    for b in range(600):
        k = rng.integers(0, G, G)
        d = analyze(k)
        bs[b] = np.concatenate([d["own"], d["cr"], [d["exc"]], d["f"], [d["tot"]]])
    se = bs.std(axis=0, ddof=1)
    f = a["f"]; own = a["own"]; cr = a["cr"]
    r13 = (cr[1] / (2 * f[0] * f[2]) + 1.0) if f[0] * f[2] > 0 else 0
    r12 = (cr[0] / (2 * f[0] * f[1]) + 1.0) if f[0] * f[1] > 0 else 0
    r23 = (cr[2] / (2 * f[1] * f[2]) + 1.0) if f[1] * f[2] > 0 else 0
    print("%3d %6d %8.5f | %6.4f %6.4f %6.4f | %+8.5f %+8.5f %+8.5f | %+8.5f %+8.5f %+8.5f | %8.1e %6.3f %6.3f %6.3f" %
          (n, G, a["exc"], f[0], f[1], f[2], own[0], own[1], own[2], cr[0], cr[1], cr[2], a["tot"] - a["exc"], r13, r12, r23))
    print("       se: own=(%.5f,%.5f,%.5f) cr=(%.5f,%.5f,%.5f) exc=%.5f | ratio_s: c1=%.4f pfm=%.4f an=%.4f | (r_an-1)sqrt(n)=%.3f | own_an/exc=%.3f | (R13-1)sqrt(n)=%.3f"
          % (se[0], se[1], se[2], se[3], se[4], se[5], se[8], a["M"][0,0]/f[0]**2, a["M"][1,1]/f[1]**2, a["M"][2,2]/f[2]**2,
             (a["M"][2,2]/f[2]**2 - 1) * math.sqrt(n), own[2]/a["exc"], (r13 - 1) * math.sqrt(n)))
    out[n] = dict(G=G, exc=a["exc"], exc_se=float(se[8]), f=f.tolist(), own=own.tolist(), own_se=se[:3].tolist(),
                  cr=cr.tolist(), cr_se=se[3:6].tolist(), r13=r13, r12=r12, r23=r23,
                  ratio=cnt.mean(axis=0).tolist())
json.dump(out, open("logs/r1624m_sectors_pool.json", "w"), indent=1)
