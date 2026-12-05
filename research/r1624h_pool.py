# -*- coding: utf-8 -*-
# r1624h_pool.py : POOLED far-n master table (all runs at the same n concatenated) + constants.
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

def pooled(n):
    N = np.concatenate([np.array(r["pg"]["N"], float) for r in runs[n]])
    cnt = np.concatenate([np.array(r["pg"]["cnt"], float) for r in runs[n]])
    mat = np.concatenate([np.array(r["pg"]["mat"], float) for r in runs[n]])
    return N, cnt, mat

rng = np.random.default_rng(20261024)
def boot(fn, G, nb=1500):
    vals = np.empty(nb)
    for b in range(nb):
        k = rng.integers(0, G, G)
        vals[b] = fn(k)
    return float(vals.std(ddof=1))

res = []
print("%3s %6s %9s %9s %8s %8s %8s %8s %8s %8s %8s %8s %8s %7s %7s" %
      ("n", "G", "EX", "EX_c1", "exc_raw", "btSE", "exc_c1", "C1", "exc_pf", "Cpf", "f_an", "exc_an", "Can", "trim1", "medbt"))
for n in sorted(runs):
    N, cnt, mat = pooled(n)
    G = len(N); EX = N.mean(); EX1 = cnt[:, 0].mean(); EXa = cnt[:, 2].mean(); EXp = (cnt[:, 0] + cnt[:, 1]).mean()
    f = lambda k: (N[k] ** 2).mean() / N[k].mean() ** 2 - 1.0
    fc1 = lambda k: mat[k, 0, 0].mean() / cnt[k, 0].mean() ** 2 - 1.0
    fpf = lambda k: (mat[k, 0, 0] + mat[k, 0, 1] + mat[k, 1, 0] + mat[k, 1, 1]).mean() / (cnt[k, 0] + cnt[k, 1]).mean() ** 2 - 1.0
    fan = lambda k: mat[k, 2, 2].mean() / cnt[k, 2].mean() ** 2 - 1.0
    idx = np.arange(G)
    exc, e1, ep, ea = f(idx), fc1(idx), fpf(idx), fan(idx)
    seb = boot(f, G); se1 = boot(fc1, G); sfan = boot(fan, G)
    # trimmed 1% of graphs (by N^2 weight)
    w = N ** 2; keep = np.argsort(-w)[int(0.01 * G):]
    trim = f(keep)
    # median of 10 batch excesses
    e = np.linspace(0, G, 11).astype(int)
    med = float(np.median([f(np.arange(e[i], e[i + 1])) for i in range(10)]))
    fam = EXa / EX; f1pf = EX1 / EXp
    row = dict(n=n, G=G, EX=EX, EX1=EX1, EXa=EXa, EXp=EXp, exc=exc, se=seb, e1=e1, se1=se1, ep=ep, ep_se=boot(fpf, G),
               ea=ea, ea_se=sfan, f_an=fam, f1pf=f1pf, trim=trim, medbt=med)
    res.append(row)
    print("%3d %6d %9.1f %9.1f %+8.5f %8.5f %+8.5f %8.4f %+8.5f %8.4f %8.4f %+8.5f %8.3f %+7.4f %+7.4f" %
          (n, G, EX, EX1, exc, seb, e1, (e1) * math.sqrt(n), ep, ep * math.sqrt(n), fam, ea, (ea) * math.sqrt(n), trim, med))
json.dump(res, open("logs/r1624h_pool.json", "w"), indent=1)

def wmean(vals, ses):
    v = np.array(vals); s = np.array(ses); w = 1.0 / s ** 2
    m = (w * v).sum() / w.sum(); chi2 = float((w * (v - m) ** 2).sum())
    return m, math.sqrt(1.0 / w.sum()), chi2, len(v) - 1
print()
for lo in (12, 15, 18, 21, 24, 27, 30):
    sub = [r for r in res if r["n"] >= lo]
    if len(sub) < 3: continue
    m, s, c2, dof = wmean([r["e1"] * math.sqrt(r["n"]) for r in sub], [r["se1"] * math.sqrt(r["n"]) for r in sub])
    print("C1  n>=%2d (%2d pts): %.4f +- %.4f   chi2=%.1f/%d" % (lo, len(sub), m, s, c2, dof))
for lo in (18, 21, 24):
    sub = [r for r in res if r["n"] >= lo]
    m, s, c2, dof = wmean([r["ea"] * math.sqrt(r["n"]) for r in sub], [r["ea_se"] * math.sqrt(r["n"]) for r in sub])
    print("Can n>=%2d (%2d pts): %.4f +- %.4f   chi2=%.1f/%d" % (lo, len(sub), m, s, c2, dof))
sub = [r for r in res if r["n"] >= 12]
m, s, c2, dof = wmean([r["ep"] * math.sqrt(r["n"]) for r in sub], [r["ep_se"] * math.sqrt(r["n"]) for r in sub])
print("Cpf n>=12 (%2d pts): %.4f +- %.4f   chi2=%.1f/%d" % (len(sub), m, s, c2, dof))
# decay rates
def fit(xs, ys, ses):
    x = np.array(xs, float); y = np.array(ys, float); s = np.array(ses, float); w = 1.0 / s ** 2
    xm = (w * x).sum() / w.sum(); ym = (w * y).sum() / w.sum()
    b = (w * (x - xm) * (y - ym)).sum() / (w * (x - xm) ** 2).sum(); a = ym - b * xm
    return a, b, float((w * (y - a - b * x) ** 2).sum()), len(x) - 2
xs = [r["n"] for r in res]
a, b, c2, dof = fit(xs, [math.log(r["EX"]) for r in res], [0.001] * len(res))
print("ln EX  = %+.4f %+.5f n   (chi2=%.1f/%d  -> EX ~ e^{%.4f n})" % (a, b, c2, dof, b))
a, b, c2, dof = fit(xs, [math.log(r["f1pf"]) for r in res], [0.01] * len(res))
print("ln f1_pf = %+.4f %+.5f n  (chi2=%.1f/%d)" % (a, b, c2, dof))
a, b, c2, dof = fit(xs, [math.log(1.0 - r["f_an"]) for r in res], [0.02] * len(res))
print("ln(1-f_an) = %+.4f %+.5f n  (chi2=%.1f/%d)" % (a, b, c2, dof))
