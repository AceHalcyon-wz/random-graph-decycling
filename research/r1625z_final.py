# -*- coding: utf-8 -*-
# r1625z_final.py : consolidated final numbers for R1625 (exact per-graph sector moments)
import json, glob, sys, math
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
CAP = 1200  # exact_cap in r1624a_far.py (pair matrix sampled above this)

def wm(vals, ses):
    w = np.array([1.0 / s ** 2 for s in ses]); x = np.array(vals)
    m = float((w * x).sum() / w.sum()); s = float(1.0 / math.sqrt(w.sum()))
    chi2 = float((w * (x - m) ** 2).sum()); return m, s, chi2, len(x) - 1

def sector_stats(c):
    c = np.asarray(c, float); N = c.sum(axis=1)
    EX = float(N.mean())
    own = {}; ratio = {}
    for k, x in (("raw", N), ("c1", c[:, 0]), ("pfm", c[:, 1]), ("pf", N - c[:, 2]), ("an", c[:, 2])):
        m = x.mean(); ratio[k] = float((x ** 2).mean() / m ** 2)
        own[k] = float((x ** 2).mean() / EX ** 2 - (m / EX) ** 2)
    f = {k: float(v.mean() / EX) for k, v in (("c1", c[:, 0]), ("pfm", c[:, 1]), ("pf", N - c[:, 2]), ("an", c[:, 2]))}
    M = (c[:, :, None] * c[:, None, :]).mean(axis=0) / EX ** 2
    R = M / np.outer([f["c1"], f["pfm"], f["an"]], [f["c1"], f["pfm"], f["an"]])
    cross = {"12": 2 * (M[0, 1] - f["c1"] * f["pfm"]), "13": 2 * (M[0, 2] - f["c1"] * f["an"]),
             "23": 2 * (M[1, 2] - f["pfm"] * f["an"])}
    return dict(EX=EX, N=N, c=c, ratio=ratio, own=own, f=f, R=R, cross=cross,
                exc=ratio["raw"] - 1, closure=sum(own.values()) + sum(cross.values()) - (ratio["raw"] - 1))

def boot(c, nb=800, seed=7):
    rng = np.random.default_rng(seed); G = len(c); out = {k: [] for k in ("exc", "r1", "rpf", "ran")}
    for _ in range(nb):
        s = sector_stats(c[rng.integers(0, G, G)])
        out["exc"].append(s["exc"]); out["r1"].append(s["ratio"]["c1"])
        out["rpf"].append(s["ratio"]["pf"]); out["ran"].append(s["ratio"]["an"])
    return {k: float(np.std(v, ddof=1)) for k, v in out.items()}

runs = []
for path in sorted(glob.glob("logs/r1624a_far*.json")):
    if "pilot" in path: continue
    try: data = json.load(open(path, encoding="utf-8"))
    except Exception: continue
    for r in data:
        if r.get("G", 0) < 30 or r["d"] != 4: continue
        runs.append(dict(n=r["n"], G=r["G"], file=path.replace(chr(92), "/").split("/")[-1],
                         seed=r.get("seed"), swaps=r.get("swaps"), cnt=r["pg"]["cnt"], Ns=r["pg"]["N"]))
by = {}
for r in runs: by.setdefault(r["n"], []).append(r)

print("=== A. exact main table (pooled over runs at each n) ===")
print("%3s %4s %6s %9s %9s %8s %8s %8s %8s %8s %8s %8s %8s" % ("n","nr","G","EX","exc_raw","btSE","exc_c1","C1","exc_pf","Cpf","f_an","own_an","C_an"))
main = []
for n in sorted(by):
    c = np.concatenate([np.array(r["cnt"], float) for r in by[n]])
    s = sector_stats(c); b = boot(c); sn = math.sqrt(n)
    row = dict(n=n, nr=len(by[n]), G=len(c), EX=s["EX"], exc=s["exc"], se=b["exc"],
               exc_c1=s["ratio"]["c1"] - 1, C1=(s["ratio"]["c1"] - 1) * sn,
               exc_pf=s["ratio"]["pf"] - 1, Cpf=(s["ratio"]["pf"] - 1) * sn,
               f_an=s["f"]["an"], own_an=s["own"]["an"], Can=(s["ratio"]["an"] - 1) * sn,
               R13=float(s["R"][0, 2]), closure=s["closure"], se1=b["r1"], sepf=b["rpf"], sean=b["ran"],
               f_c1=s["f"]["c1"], own_c1=s["own"]["c1"], cross13=s["cross"]["13"])
    main.append(row)
    print("%3d %4d %6d %9.1f %+9.5f %9.5f %+9.5f %8.4f %+9.5f %8.4f %8.4f %+8.5f %8.4f" % (
        n, row["nr"], row["G"], row["EX"], row["exc"], row["se"], row["exc_c1"], row["C1"],
        row["exc_pf"], row["Cpf"], row["f_an"], row["own_an"], row["Can"]))
json.dump(main, open("logs/r1625z_main.json", "w"), indent=1)

print()
print("=== B. constants (exact) ===")
for lab, key, lo in (("C1", "C1", 12), ("Cpf", "Cpf", 12), ("Can", "Can", 21)):
    sub = [r for r in main if r["n"] >= lo]
    sekey = {"C1": "se1", "Cpf": "sepf", "Can": "sean"}[key]
    vals = [r[key] for r in sub]; ses = [("@" + sekey) and 0 for r in sub]
    ses = []
    for r in sub:
        # delta-method SE of C: se_ratio * sqrt(n)
        ses.append({"C1": r["se1"], "Cpf": r["sepf"], "Can": r["sean"]}[key] * math.sqrt(r["n"]))
    m, s, chi2, dof = wm(vals, ses)
    print("%-4s (n>=%2d, %2d pts): %.4f +- %.4f  chi2=%.1f/%d  scatter=%.2fx" % (lab, lo, len(sub), m, s, chi2, dof, math.sqrt(chi2 / max(1, dof))))
    for lab2, cond in (("n<=39", lambda r: r["n"] <= 39), ("n>=42", lambda r: r["n"] >= 42)):
        ss = [r for r in sub if cond(r)]
        if len(ss) < 2: continue
        v = [r[key] for r in ss]; e = [ses[[r["n"] for r in sub].index(r["n"])] for r in ss]
        m2, s2, c2, d2 = wm(v, e)
        print("      %-5s %2d pts: %.4f +- %.4f (chi2=%.1f/%d)" % (lab2, len(ss), m2, s2, c2, d2))

print()
print("=== C. run-level scatter tau (duplicate n) ===")
for key, sekey in (("exc", "se"), ("C1", "se1"), ("Cpf", "sepf"), ("Can", "sean")):
    sq = []
    for n in sorted(by):
        if len(by[n]) < 2: continue
        sn = math.sqrt(n)
        if key == "exc":
            v = np.array([sector_stats(np.array(r["cnt"], float))["ratio"]["raw"] - 1 for r in by[n]])
        else:
            kk = {"C1": "c1", "Cpf": "pf", "Can": "an"}[key]
            v = np.array([(sector_stats(np.array(r["cnt"], float))["ratio"][kk] - 1) * sn for r in by[n]])
        sq.append(float(v.var(ddof=1)))
    print("%-4s tau=%.4f  (pairs: %s)" % (key, math.sqrt(max(0.0, float(np.mean(sq)))), " ".join("%.4f" % x for x in sq)) if sq else "%-4s no duplicates" % key)

print()
print("=== D. per-run detail at duplicate n (n>=36) ===")
for n in sorted(by):
    if len(by[n]) < 2: continue
    for r in by[n]:
        s = sector_stats(np.array(r["cnt"], float)); sn = math.sqrt(n)
        print("n=%2d %-24s G=%4d EX=%9.1f exc=%+8.5f C1=%.4f Cpf=%.4f Can=%.4f f_an=%.4f" % (
            n, r["file"], r["G"], s["EX"], s["exc"], (s["ratio"]["c1"] - 1) * sn, (s["ratio"]["pf"] - 1) * sn,
            (s["ratio"]["an"] - 1) * sn, s["f"]["an"]))

print()
print("=== E. fits ===")
ns = np.array([r["n"] for r in main], float); EXs = np.array([r["EX"] for r in main])
A = np.vstack([np.ones_like(ns), ns]).T
coef, *_ = np.linalg.lstsq(A, np.log(EXs), rcond=None)
print("ln EX = %.4f %+.5f n  (EX(12)=%.1f EX(48)=%.0f)" % (coef[0], coef[1], math.exp(coef[0] + coef[1] * 12), math.exp(coef[0] + coef[1] * 48)))
for lab, arr in (("exc", np.array([r["exc"] for r in main])),
                 ("f_an", np.array([r["f_an"] for r in main])),
                 ("own_an", np.array([r["own_an"] for r in main]))):
    coef2, *_ = np.linalg.lstsq(A, np.log(np.maximum(arr, 1e-9)), rcond=None)
    print("ln %-7s = %.4f %+.5f n   (power exp of %s vs n: %.3f)" % (lab, coef2[0], coef2[1], lab, coef2[1] * float(ns.mean())))
sel = ns >= 21
p = np.polyfit(np.log(ns[sel]), np.log(np.array([r["exc"] for r in main])[sel]), 1)
print("exc ~ n^%.3f over n>=21 (log-log)" % p[0])
print("exc values n>=21: " + " ".join("%.4f" % r["exc"] for r in main if r["n"] >= 21))
