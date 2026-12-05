# -*- coding: utf-8 -*-
# r1625g_sectors_exact.py : FULLY EXACT three-sector decomposition from per-graph counts
#   (X_1=c1, X_2=pfm, X_3=anom; X_pf=X_1+X_2; X_raw=X_1+X_2+X_3).  No pair-matrix sampling anywhere.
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

def stats(c):
    """c: (G,3) per-graph sector counts -> exact sector decomposition"""
    N = c.sum(axis=1); EX = N.mean()
    M = (c[:, :, None] * c[:, None, :]).mean(axis=0) / EX ** 2   # M[s,t] = E[Xs Xt]/EX^2
    EXs = c.mean(axis=0); f = EXs / EX
    ratio_s = np.diag(M) / f ** 2
    R = M / np.outer(f, f)
    own = f ** 2 * (ratio_s - 1.0)
    cross = np.zeros(3)
    cross[0] = 2 * (M[0, 1] - f[0] * f[1])
    cross[1] = 2 * (M[0, 2] - f[0] * f[2])
    cross[2] = 2 * (M[1, 2] - f[1] * f[2])
    exc = N.dot(N).mean() / EX ** 2 - 1.0 if False else (N ** 2).mean() / EX ** 2 - 1.0
    closure = own.sum() + cross.sum() - exc
    return dict(EX=EX, EXs=EXs, f=f, M=M, ratio_s=ratio_s, R=R, own=own, cross=cross, exc=exc, closure=closure, G=len(N))

def boot_stats(c, rng, nb=1200, keys=("exc",)):
    G = len(c); out = {k: np.empty(nb) for k in ("exc", "r1", "r2", "r3", "c1", "c3", "R12", "R13", "R23", "f1", "f3")}
    for b in range(nb):
        k = rng.integers(0, G, G); s = stats(c[k])
        out["exc"][b] = s["exc"]; out["r1"][b] = s["ratio_s"][0]; out["r2"][b] = s["ratio_s"][1]; out["r3"][b] = s["ratio_s"][2]
        out["c1"][b] = s["own"][0]; out["c3"][b] = s["own"][2]
        out["R12"][b] = s["R"][0, 1]; out["R13"][b] = s["R"][0, 2]; out["R23"][b] = s["R"][1, 2]
        out["f1"][b] = s["f"][0]; out["f3"][b] = s["f"][2]
    return {k: float(v.std(ddof=1)) for k, v in out.items()}

rng = np.random.default_rng(99)
res = []
print("%3s %6s %9s %9s %9s %8s %8s %8s %8s %8s %8s %8s" % ("n", "G", "EX", "exc_raw", "btSE", "f_an", "own_an", "Can", "own_c1", "C1", "R13", "closure"))
for n in sorted(by):
    c = np.concatenate([np.array(r["pg"]["cnt"], float) for r in by[n]])
    s = stats(c); se = boot_stats(c, rng)
    row = dict(n=n, G=len(c), EX=s["EX"], exc=s["exc"], se=se["exc"], f_an=s["f"][2], f_c1=s["f"][0],
               ratio_s=s["ratio_s"].tolist(), own=s["own"].tolist(), cross=s["cross"].tolist(),
               R=s["R"].tolist(), f=s["f"].tolist(), closure=s["closure"],
               own_an_se=se["c3"], own_c1_se=se["c1"], r3_se=se["r3"], r1_se=se["r1"],
               R13_se=se["R13"], f_an_se=se["f3"], f_c1_se=se["f1"])
    res.append(row)
    print("%3d %6d %9.1f %+9.5f %9.5f %8.4f %+8.4f %8.4f %+8.4f %8.4f %8.4f %9.1e" % (
        n, len(c), s["EX"], s["exc"], se["exc"], s["f"][2], s["own"][2], (s["ratio_s"][2] - 1.0) * math.sqrt(n),
        s["own"][0], (s["ratio_s"][0] - 1.0) * math.sqrt(n), s["R"][0, 2], abs(s["closure"])))
# note: the C1 column above is not meaningful; print the proper table below
json.dump(res, open("logs/r1625g_sectors_exact.json", "w"), indent=1)

print()
print("=== exact sector constants (ratio_s - 1)*sqrt(n) ===")
print("%3s %8s %8s %8s %10s %10s %10s" % ("n", "ratio_1", "ratio_2", "ratio_3", "C1", "Cpf", "Can"))
for r in res:
    n = r["n"]; f = r["f"]; rt = r["ratio_s"]
    C1 = (rt[0] - 1) * math.sqrt(n); Cpf = (rt[0] - 1) * math.sqrt(n); Can = (rt[2] - 1) * math.sqrt(n)
    print("%3d %8.4f %8.4f %8.4f %10.4f %10.4f %10.4f" % (n, rt[0], rt[1], rt[2], C1, float("nan"), Can))
print()
print("=== exact decomposition: own / cross / total (closure must be ~0) ===")
for r in res:
    f = np.array(r["f"]); own = np.array(r["own"]); cr = np.array(r["cross"])
    print("n=%2d f=(%.4f,%.4f,%.4f) own=(%+.5f,%+.5f,%+.5f) cross12=%+.5f cross13=%+.5f cross23=%+.5f  sum=%+.5f exc=%+.5f R13=%.4f" % (
        r["n"], f[0], f[1], f[2], own[0], own[1], own[2], cr[0], cr[1], cr[2], own.sum() + cr.sum(), r["exc"], r["R"][0][2]))
