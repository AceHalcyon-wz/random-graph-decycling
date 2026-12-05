# -*- coding: utf-8 -*-
# r1625i_ranef.py : random-effects (run-level) variance of the sector constants
#   For each n with >=2 independent runs: between-run mean-square - within-run variance => tau^2
#   Then honest pooled uncertainty: sqrt(tau^2/K + within^2-weighted).
import json, glob, sys, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def consts(cnt):
    c = np.asarray(cnt, float)
    N = c.sum(axis=1)
    out = dict(EX=float(N.mean()))
    for key, x in (("raw", N), ("c1", c[:, 0]), ("pf", N - c[:, 2]), ("an", c[:, 2])):
        m = x.mean(); out[key] = float((x ** 2).mean() / m ** 2 - 1.0) if m > 0 else float("nan")
    out["f_an"] = float(c[:, 2].mean() / N.mean())
    return out

runs = []
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r.get("G", 0) < 30 or r["d"] != 4: continue
        s = consts(r["pg"]["cnt"])
        runs.append(dict(n=r["n"], G=r["G"], file=path.split("\\")[-1], **s))
by = {}
for r in runs: by.setdefault(r["n"], []).append(r)

KEYS = [("raw", 1.0), ("c1", 1.0), ("pf", 1.0), ("an", 1.0)]
print("=== per-n run-level dispersion of C = (ratio-1)*sqrt(n) ===")
print("%3s %5s %6s %8s %8s %8s %8s %8s %8s" % ("n", "runs", "G_tot", "C_raw", "C_c1", "C_pf", "C_an", "sd_c1", "sd_an"))
sd_pool = {k: [] for k, _ in KEYS}
for n in sorted(by):
    sn = math.sqrt(n)
    row = by[n]
    def cs(key): return np.array([r[key] * sn for r in row])
    def sd(key): return float(cs(key).std(ddof=1)) if len(row) > 1 else float("nan")
    print("%3d %5d %6d %8.3f %8.3f %8.3f %8.3f %8s %8s" % (
        n, len(row), sum(r["G"] for r in row), cs("raw").mean(), cs("c1").mean(), cs("pf").mean(), cs("an").mean(),
        ("%.3f" % sd("c1")) if len(row) > 1 else "-", ("%.3f" % sd("an")) if len(row) > 1 else "-"))
    for k, _ in KEYS:
        v = cs(k)
        for x in v: sd_pool[k].append((n, x, len(row)))

print()
print("=== random-effects estimate of run-level scatter tau (duplicate n only) ===")
for k, _ in KEYS:
    ss = []
    for n in sorted(by):
        row = by[n]
        if len(row) < 2: continue
        sn = math.sqrt(n); v = np.array([r[k] * sn for r in row])
        ss.append(float(v.var(ddof=1)))
    if not ss:
        print("%-4s no duplicates" % k); continue
    tau = math.sqrt(max(0.0, float(np.mean(ss))))
    print("%-4s tau=%.4f  (from %d duplicate pairs: %s)" % (k, tau, len(ss), " ".join("%.4f" % s for s in ss)))

print()
print("=== pooled constants with/without tau inflation ===")
for k, _ in KEYS:
    vals = np.array([x for (n, x, nr) in sd_pool[k]]); w = np.ones(len(vals))
    m = float((vals * w).sum() / w.sum())
    se_stat = float(vals.std(ddof=1) / math.sqrt(len(vals)))
    print("%-4s mean=%.4f  se_stat=%.4f  n_pts=%d  sd=%.4f" % (k, m, se_stat, len(vals), float(vals.std(ddof=1))))
