# -*- coding: utf-8 -*-
# r1625f_exact.py : EXACT sector moments from per-graph counts (no pair-matrix sampling).
#   X_raw = N, X_c1 = cnt[:,0], X_anom = cnt[:,2], X_pf = N - cnt[:,2].
# Also quantifies the pair-matrix (mat) sampling noise: rms of mat[s,s]/cnt_s^2 - 1.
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
by = {}
for r in runs: by.setdefault(r["n"], []).append(r)

def ratios(N, c1, ca):
    """exact own/combined second-moment ratios"""
    pf = N - ca
    def rt(v): return float((v ** 2).mean() / v.mean() ** 2)
    return dict(raw=rt(N), c1=rt(c1), an=rt(ca), pf=rt(pf), EX=N.mean(), EX1=c1.mean(), EXa=ca.mean(), EXp=pf.mean())

def boot_ratios(N, c1, ca, rng, nb=1200):
    G = len(N); out = {k: np.empty(nb) for k in ("raw", "c1", "an", "pf")}
    for b in range(nb):
        k = rng.integers(0, G, G); d = ratios(N[k], c1[k], ca[k])
        for key in out: out[key][b] = d[key]
    return {k: float(v.std(ddof=1)) for k, v in out.items()}

rng = np.random.default_rng(4242)
res = []
print("%3s %6s %9s %9s %9s %9s %9s %8s %8s %8s   %s" % ("n", "G", "EX", "exc_raw", "exc_c1", "exc_pf", "exc_an", "C1", "Cpf", "Can", "mat-noise rms"))
for n in sorted(by):
    N = np.concatenate([np.array(r["pg"]["N"], float) for r in by[n]])
    c = np.concatenate([np.array(r["pg"]["cnt"], float) for r in by[n]])
    mat = np.concatenate([np.array(r["pg"]["mat"], float) for r in by[n]])
    Nv, c1, ca = N, c[:, 0], c[:, 2]
    d = ratios(Nv, c1, ca); se = boot_ratios(Nv, c1, ca, rng)
    # mat sampling noise rms (only for graphs whose mat was sampled; detect by inequality of mat00 vs cnt0^2)
    sampled = Nv > 1200
    ok = sampled & (c1 > 0)
    rel = mat[ok, 0, 0] / (c1[ok] ** 2) - 1.0
    noise = float(np.sqrt(np.mean(rel ** 2))) if ok.any() else 0.0
    res.append(dict(n=n, G=len(N), EX=d["EX"], EX1=d["EX1"], EXa=d["EXa"], EXp=d["EXp"],
                    exc=d["raw"] - 1, se=se["raw"], e1=d["c1"] - 1, se1=se["c1"],
                    ea=d["an"] - 1, ea_se=se["an"], ep=d["pf"] - 1, ep_se=se["pf"],
                    mat_noise=noise, n_sampled=int(sampled.sum())))
    print("%3d %6d %9.1f %+9.5f %+9.5f %+9.5f %+9.5f %8.4f %8.4f %8.4f   %s" % (
        n, len(N), d["EX"], d["raw"] - 1, d["c1"] - 1, d["pf"] - 1, d["an"] - 1,
        (d["c1"] - 1) * math.sqrt(n), (d["pf"] - 1) * math.sqrt(n), (d["an"] - 1) * math.sqrt(n),
        "%.3f (%d/%d graphs)" % (noise, int(sampled.sum()), len(N))))
json.dump(res, open("logs/r1625f_exact.json", "w"), indent=1)

def wm(vals, ses):
    v = np.array(vals, float); s = np.array(ses, float); w = 1 / s ** 2
    m = float((w * v).sum() / w.sum()); return m, float(math.sqrt(1 / w.sum())), float((w * (v - m) ** 2).sum()), len(v) - 1

print()
print("=== exact constants (weighted mean of excess*sqrt(n)) ===")
SEKEY = {"e1": "se1", "ep": "ep_se", "ea": "ea_se"}
for key, lab, lo in (("e1", "C1", 12), ("ep", "Cpf", 12), ("ea", "Can", 21)):
    sub = [r for r in res if r["n"] >= lo]
    m, s, chi2, dof = wm([r[key] * math.sqrt(r["n"]) for r in sub], [r[SEKEY[key]] * math.sqrt(r["n"]) for r in sub])
    print("%-4s (n>=%2d, %2d pts): %.4f +- %.4f   chi2=%.1f/%d  scatter=%.2fx" % (lab, lo, len(sub), m, s, chi2, dof, math.sqrt(chi2 / max(1, dof))))
for lo, hi, tag in ((12, 39, "n<=39"), (42, 49, "n>=42")):
    sub = [r for r in res if lo <= r["n"] <= hi]
    line = []
    for key, lab in (("e1", "C1"), ("ep", "Cpf"), ("ea", "Can")):
        if not sub: continue
        m, s, chi2, dof = wm([r[key] * math.sqrt(r["n"]) for r in sub], [r[SEKEY[key]] * math.sqrt(r["n"]) for r in sub])
        line.append("%s=%.4f+-%.4f" % (lab, m, s))
    print("%-7s %s" % (tag, "  ".join(line)))
