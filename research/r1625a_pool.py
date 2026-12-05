# -*- coding: utf-8 -*-
# r1625a_pool.py : pooled far-n table including G>=30 runs (n=48 pilot), with per-run breakdown.
import json, sys, glob, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

files = sorted(glob.glob("logs/r1624a_far*.json"))
runs = []
for path in files:
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r.get("G", 0) < 30 or r["d"] != 4: continue
        r["_src"] = path
        runs.append(r)
by = {}
for r in runs: by.setdefault(r["n"], []).append(r)

def rstat(r):
    N = np.array(r["pg"]["N"], float); cnt = np.array(r["pg"]["cnt"], float); mat = np.array(r["pg"]["mat"], float)
    exc = (N ** 2).mean() / N.mean() ** 2 - 1.0
    e1 = mat[:, 0, 0].mean() / cnt[:, 0].mean() ** 2 - 1.0
    ep = (mat[:, 0, 0] + mat[:, 0, 1] + mat[:, 1, 0] + mat[:, 1, 1]).mean() / (cnt[:, 0] + cnt[:, 1]).mean() ** 2 - 1.0
    ea = mat[:, 2, 2].mean() / cnt[:, 2].mean() ** 2 - 1.0
    return dict(G=r["G"], EX=r["EX"], exc=exc, e1=e1, ep=ep, ea=ea, fan=cnt[:, 2].mean() / N.mean())

print("=== per-run ===")
print("%3s %5s %8s %10s %9s %9s %8s %8s %7s %s" % ("n", "G", "EX", "exc_raw", "exc_c1", "C1", "exc_an", "Can", "f_an", "file"))
per = {}
for n in sorted(by):
    for r in by[n]:
        s = rstat(r)
        per.setdefault(n, []).append(s)
        print("%3d %5d %8.1f %+10.5f %+9.5f %8.3f %+8.5f %8.3f %7.4f %s" % (
            n, s["G"], s["EX"], s["exc"], s["e1"], s["e1"] * math.sqrt(n), s["ea"], s["ea"] * math.sqrt(n), s["fan"], r["_src"].split("/")[-1]))

def pooled(n):
    N = np.concatenate([np.array(r["pg"]["N"], float) for r in by[n]])
    cnt = np.concatenate([np.array(r["pg"]["cnt"], float) for r in by[n]])
    mat = np.concatenate([np.array(r["pg"]["mat"], float) for r in by[n]])
    return N, cnt, mat

rng = np.random.default_rng(20261025)
def boot(fn, G, nb=1500):
    vals = np.empty(nb)
    for b in range(nb):
        k = rng.integers(0, G, G)
        vals[b] = fn(k)
    return float(vals.std(ddof=1))

res = []
print()
print("=== pooled ===")
print("%3s %6s %9s %9s %9s %8s %8s %8s %8s %8s %8s %7s" % ("n", "G", "EX", "exc_raw", "btSE", "exc_c1", "C1", "exc_pf", "Cpf", "exc_an", "Can", "f_an"))
for n in sorted(by):
    N, cnt, mat = pooled(n); G = len(N)
    f = lambda k: (N[k] ** 2).mean() / N[k].mean() ** 2 - 1.0
    fc1 = lambda k: mat[k, 0, 0].mean() / cnt[k, 0].mean() ** 2 - 1.0
    fpf = lambda k: (mat[k, 0, 0] + mat[k, 0, 1] + mat[k, 1, 0] + mat[k, 1, 1]).mean() / (cnt[k, 0] + cnt[k, 1]).mean() ** 2 - 1.0
    fan = lambda k: mat[k, 2, 2].mean() / cnt[k, 2].mean() ** 2 - 1.0
    idx = np.arange(G)
    exc, e1, ep, ea = f(idx), fc1(idx), fpf(idx), fan(idx)
    se = boot(f, G); se1 = boot(fc1, G); sep = boot(fpf, G); sea = boot(fan, G)
    res.append(dict(n=n, G=G, EX=N.mean(), exc=exc, se=se, e1=e1, se1=se1, ep=ep, ep_se=sep, ea=ea, ea_se=sea, f_an=cnt[:, 2].mean() / N.mean()))
    print("%3d %6d %9.1f %+9.5f %9.5f %+9.5f %8.4f %+9.5f %8.4f %+9.5f %8.3f %7.4f" % (
        n, G, N.mean(), exc, se, e1, e1 * math.sqrt(n), ep, ep * math.sqrt(n), ea, ea * math.sqrt(n), cnt[:, 2].mean() / N.mean()))
json.dump(res, open("logs/r1625a_pool.json", "w"), indent=1)

# seed scatter vs pooled SE (only for n with >=3 runs)
print()
print("=== run-to-run scatter (checks whether pooled SE is honest) ===")
for n in sorted(per):
    if len(per[n]) < 3: continue
    v = np.array([p["exc"] for p in per[n]]); g = np.array([p["G"] for p in per[n]])
    pooled_se = [r["se"] for r in res if r["n"] == n][0]
    print("n=%2d runs=%d  excess=%.5f  run-sd=%.5f  sem(run-sd/sqrt(k))=%.5f  pooled btSE=%.5f  ratio=%.2f" % (
        n, len(v), v.mean(), v.std(ddof=1), v.std(ddof=1) / math.sqrt(len(v)), pooled_se, (v.std(ddof=1) / math.sqrt(len(v))) / pooled_se))
