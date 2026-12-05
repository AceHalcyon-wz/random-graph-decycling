# -*- coding: utf-8 -*-
# r1624b_analysis.py : far-n series (n=12..42) analysis for the (A4) independent-set second moment.
#   ratio_raw = mean(N^2)/mean(N)^2 ; ratio_c1 = sum(mat00)/sum(N1^2) ; excess_c1 ; f1 = EX1/EXraw
#   Corr := excess_c1 - 1/EX1  (R1622: the sqrt(n) law is carried by non-diagonal overlap correlations)
#   jackknife SEs over graphs; growth exponents; C1 = (ratio_c1-1)sqrt(n) plateau test.
import json, sys, glob, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

rows = {}
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    try:
        data = json.load(open(path, encoding="utf-8"))
    except Exception:
        continue
    for r in data:
        if r.get("G", 0) < 100:
            continue
        key = (r["d"], r["n"])
        if key not in rows or r["G"] > rows[key]["G"]:
            rows[key] = r

def stats(r):
    N = np.array(r["pg"]["N"], dtype=float)
    cnt = np.array(r["pg"]["cnt"], dtype=float)
    mat = np.array(r["pg"]["mat"], dtype=float)
    N1 = cnt[:, 0]; N2 = cnt[:, 2]; Np = cnt[:, 0] + cnt[:, 1]
    out = {}
    out["G"] = len(N)
    out["EX"] = N.mean()
    out["EX1"] = N1.mean(); out["EXp"] = Np.mean(); out["EXa"] = N2.mean()
    out["f1"] = N1.sum() / N.sum(); out["fp"] = Np.sum() / N.sum()
    # ratios as ratio-of-sums over graphs
    out["ratio_raw"] = (N ** 2).mean() / N.mean() ** 2
    out["ratio_c1"] = mat[:, 0, 0].mean() / N1.mean() ** 2
    out["ratio_pf"] = (mat[:, 0, 0] + mat[:, 0, 1] + mat[:, 1, 0] + mat[:, 1, 1]).mean() / Np.mean() ** 2
    out["ratio_an"] = mat[:, 2, 2].mean() / N2.mean() ** 2
    out["excess"] = out["ratio_raw"] - 1.0
    out["exc1"] = out["ratio_c1"] - 1.0
    out["excp"] = out["ratio_pf"] - 1.0
    out["exca"] = out["ratio_an"] - 1.0
    out["Corr"] = out["exc1"] - 1.0 / out["EX1"]
    # jackknife
    def jk(fn):
        G = len(N); vals = np.empty(G)
        for t in range(G):
            keep = np.ones(G, bool); keep[t] = False
            vals[t] = fn(keep)
        return float(np.sqrt((G - 1) / G * ((vals - vals.mean()) ** 2).sum()))
    out["se_raw"] = jk(lambda k: (N[k] ** 2).mean() / N[k].mean() ** 2 - 1.0)
    out["se_c1"] = jk(lambda k: mat[k, 0, 0].mean() / N1[k].mean() ** 2 - 1.0)
    out["se_pf"] = jk(lambda k: (mat[k, 0, 0] + mat[k, 0, 1] + mat[k, 1, 0] + mat[k, 1, 1]).mean() / Np[k].mean() ** 2 - 1.0)
    out["se_EX"] = float(N.std(ddof=1) / math.sqrt(len(N)))
    out["se_EX1"] = float(N1.std(ddof=1) / math.sqrt(len(N1)))
    # robust batch-means SEs (heavy tails: delete-one jackknife can underestimate)
    def bt(fn, nb=10):
        G = len(N); edges = np.linspace(0, G, nb + 1).astype(int)
        vals = np.array([fn(np.arange(edges[i], edges[i + 1])) for i in range(nb)])
        return float(vals.std(ddof=1) / math.sqrt(nb))
    out["se_raw_bt"] = bt(lambda k: (N[k] ** 2).mean() / N[k].mean() ** 2 - 1.0)
    out["se_c1_bt"] = bt(lambda k: mat[k, 0, 0].mean() / N1[k].mean() ** 2 - 1.0)
    out["se_pf_bt"] = bt(lambda k: (mat[k,0,0]+mat[k,0,1]+mat[k,1,0]+mat[k,1,1]).mean() / Np[k].mean() ** 2 - 1.0)
    out["N_max_over_mean"] = float(N.max() / N.mean())
    out["N_q99_over_mean"] = float(np.quantile(N, 0.99) / N.mean())
    return out

sel = sorted([k for k in rows if k[0] == 4])
print("d=4 far-n series (beta=1/3)")
print("%3s %5s %9s %9s %9s %9s %8s %8s %8s %8s %8s %8s %8s" %
      ("n", "G", "EX", "EX_c1", "EX_an", "f1", "exc_raw", "exc_c1", "exc_pf", "C1", "Corr", "Corr*sqrtn", "exc_an"))
res = []
for (d, n) in sel:
    s = stats(rows[(d, n)])
    s["n"] = n
    C1 = s["exc1"] * math.sqrt(n)
    s["C1"] = C1; s["Corr_sqrtn"] = s["Corr"] * math.sqrt(n)
    res.append(s)
    print("%3d %5d %9.2f %9.2f %9.2f %8.4f %8.5f %8.5f %8.5f %8.4f %8.5f %8.4f %8.5f" %
          (n, s["G"], s["EX"], s["EX1"], s["EXa"], s["f1"], s["excess"], s["exc1"], s["excp"],
           C1, s["Corr"], s["Corr_sqrtn"], s["exca"]))
    print("     +-  %9s %9s %9s %8s %8.5f %8.5f %8.5f %8s %8s" %
          ("", "", "", "", s["se_raw"], s["se_c1"], s["se_pf"], "", ""))
    print("     bt  %9s %9s %9s %8s %8.5f %8.5f %8.5f %8s %8s   Nmax/N=%.2f" % ("", "", "", "", s["se_raw_bt"], s["se_c1_bt"], s["se_pf_bt"], "", "", s["N_max_over_mean"]))
print()
print("weighted fits (weights 1/se^2), d=4")
def wfit(xs, ys, ses):
    w = np.array([1.0 / (s * s) for s in ses]); x = np.array(xs, float); y = np.array(ys, float)
    sw = w.sum(); xm = (w * x).sum() / sw; ym = (w * y).sum() / sw
    b = (w * (x - xm) * (y - ym)).sum() / (w * (x - xm) ** 2).sum(); a = ym - b * xm
    chi2 = float((w * (y - a - b * x) ** 2).sum()); dof = len(xs) - 2
    return a, b, chi2, dof
# (1) C1 plateau over ranges
for lo in (12, 15, 18, 21, 24):
    sub = [s for s in res if s["n"] >= lo]
    if len(sub) < 3: continue
    Cm = wfit([math.log(s["n"]) for s in sub], [s["C1"] for s in sub], [9e9] * 0) if False else None
    C = np.array([s["C1"] for s in sub]); se = np.array([max(s["se_c1"], s["se_c1_bt"]) * math.sqrt(s["n"]) for s in sub])
    w = 1.0 / se ** 2; Cw = (w * C).sum() / w.sum(); chi2 = float((w * (C - Cw) ** 2).sum()); dof = len(sub) - 1
    print("  C1 plateau n>=%2d : C1=%.4f +- %.4f   chi2=%.2f/%d" % (lo, Cw, math.sqrt(1.0 / w.sum()), chi2, dof))
# (2) ambient excess exponent: log excess vs log n
xs = [math.log(s["n"]) for s in res]; ys = [math.log(s["excess"]) for s in res]
ses = [max(s["se_raw"], s["se_raw_bt"]) / s["excess"] for s in res]
a, b, chi2, dof = wfit(xs, ys, ses)
print("  ambient excess ~ n^p : p=%.3f +- (chi2=%.1f/%d)  [fit on n=%d..%d]" % (b, chi2, dof, res[0]["n"], res[-1]["n"]))
# (3) growth exponents of EX, EX_c1, EX_an
for key, lab in (("EX", "EX_raw"), ("EX1", "EX_c1"), ("EXa", "EX_an")):
    xs2 = [s["n"] for s in res]; ys2 = [math.log(s[key]) for s in res]
    ses2 = [(s["se_EX"] if key == "EX" else s["se_EX1"]) / s[key] for s in res]
    a2, b2, c2, d2 = wfit(xs2, ys2, ses2)
    print("  ln %-7s = %+.4f n %+.4f   (rate se=%.4f, chi2=%.1f/%d)" % (lab, a2, b2, 1.0 / math.sqrt((np.array([1/(q*q) for q in ses2]) * (np.array(xs2) - np.average(xs2, weights=[1/(q*q) for q in ses2]))**2).sum()), c2, d2))
# (4) f1 decay
xs3 = [s["n"] for s in res]; ys3 = [math.log(s["f1"]) for s in res]
a3, b3, c3, d3 = wfit(xs3, ys3, [0.02] * len(res))
print("  ln f1 = %+.4f %+.4f n   (chi2=%.1f/%d)" % (a3, b3, c3, d3))
# (4b) C_amb := excess/sqrt(n) plateau  (the ambient family's own sqrt(n) law)
for lo in (12, 15, 18, 21, 24, 27):
    sub = [s for s in res if s["n"] >= lo]
    if len(sub) < 3: continue
    C = np.array([s["excess"] / math.sqrt(s["n"]) for s in sub])
    se = np.array([max(s["se_raw"], s["se_raw_bt"]) / math.sqrt(s["n"]) for s in sub])
    w = 1.0 / se ** 2; Cw = (w * C).sum() / w.sum(); chi2 = float((w * (C - Cw) ** 2).sum())
    print("  C_amb plateau n>=%2d : C_amb=%.5f +- %.5f   chi2=%.2f/%d" % (lo, Cw, math.sqrt(1.0 / w.sum()), chi2, len(sub) - 1))
# (4c) C_pf := excess_pf/sqrt(n)
for lo in (15, 21):
    sub = [s for s in res if s["n"] >= lo]
    if len(sub) < 3: continue
    C = np.array([s["excp"] / math.sqrt(s["n"]) for s in sub])
    se = np.array([max(s["se_pf"], s["se_pf_bt"]) / math.sqrt(s["n"]) for s in sub])
    w = 1.0 / se ** 2; Cw = (w * C).sum() / w.sum(); chi2 = float((w * (C - Cw) ** 2).sum())
    print("  C_pf  plateau n>=%2d : C_pf=%.5f +- %.5f   chi2=%.2f/%d" % (lo, Cw, math.sqrt(1.0 / w.sum()), chi2, len(sub) - 1))
# (5) Corr*sqrt(n) plateau
sub = [s for s in res if s["n"] >= 18]
C = np.array([s["Corr_sqrtn"] for s in sub]); se = np.array([s["se_c1"] * math.sqrt(s["n"]) for s in sub])
w = 1.0 / se ** 2; Cw = (w * C).sum() / w.sum(); chi2 = float((w * (C - Cw) ** 2).sum())
print("  Corr*sqrt(n) plateau n>=18: %.4f +- %.4f  chi2=%.2f/%d" % (Cw, math.sqrt(1/w.sum()), chi2, len(sub)-1))
json.dump(res, open("logs/r1624b_analysis.json", "w"), indent=1)
print("saved logs/r1624b_analysis.json")
