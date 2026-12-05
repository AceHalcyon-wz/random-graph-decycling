import json, glob, math, os, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def load_rows():
    rows = {}
    for pat in ("logs/r1632b_d4_n*.json", "logs/r1634a_d4_n*.json"):
        for p in sorted(glob.glob(pat)):
            try: d = json.load(open(p))
            except Exception: continue
            runs = d if isinstance(d, list) else [d]
            for run in runs:
                if not (isinstance(run, dict) and run.get("rows")): continue
                n = int(run["n"])
                rows.setdefault(n, []).extend(run["rows"])
    return rows

def prepare(rows):
    R = [r for r in rows if r["X_raw"] > 1 and r["X_pf"] >= 1]
    x = np.log(np.array([r["X_raw"] for r in R], float))
    z = np.log(np.array([r["X_pf"] for r in R], float)) - x
    cov = {k: np.array([r[k] for r in R], float) for k in ("T3", "T4", "T5", "T6", "K4", "BF", "lam2", "lamn")}
    return x, z, cov

def design(cov, keys):
    cols = [np.ones(len(cov["T3"]))]
    for k in keys: cols.append(np.log(np.maximum(cov[k], 1e-9)) if k in ("T6", "K4", "BF") else cov[k])
    return np.column_stack(cols)

def fit(A, y):
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = y - A @ c
    return c, res

def r2(y, res):
    return 1.0 - float(np.var(res, ddof=1)) / float(np.var(y, ddof=1))

def decompose(x, z, cov, keys):
    A = design(cov, keys)
    _, er = fit(A, x); _, ep = fit(A, z)
    R2r = r2(x, er); R2p = r2(z, ep)
    rhoE = float(np.corrcoef(er, ep)[0, 1])
    fr = A @ fit(A, x)[0]; fp = A @ fit(A, z)[0]
    corrL = float(np.corrcoef(fr, fp)[0, 1])
    Aq = math.sqrt(max(R2r, 0)) * math.sqrt(max(R2p, 0)) * corrL
    B = math.sqrt(max(1 - R2r, 0)) * math.sqrt(max(1 - R2p, 0)) * rhoE
    corr = float(np.corrcoef(x, z)[0, 1])
    phir = math.acos(math.sqrt(max(min(R2r, 1.0), 0))); phip = math.acos(math.sqrt(max(min(R2p, 1.0), 0)))
    kmin = 1 - math.cos(phir - phip)
    return dict(corr=corr, A=Aq, B=B, closure=corr - (Aq + B), R2r=R2r, R2p=R2p, rhoE=rhoE, corrL=corrL,
                kappa=1 - abs(corr), kmin=kmin, gap=R2r - R2p,
                theta=math.degrees(math.acos(max(min(corrL, 1), -1))))

SETS = {"T": ("T3", "T4", "T5"), "T+l": ("T3", "T4", "T5", "lamn"), "T+6": ("T3", "T4", "T5", "T6"),
        "T+6l": ("T3", "T4", "T5", "T6", "lamn"), "ALL": ("T3", "T4", "T5", "T6", "K4", "BF", "lam2", "lamn")}
rows = load_rows()
ns = sorted(rows)
print("available n:", {n: len(rows[n]) for n in ns})
prep = {n: prepare(rows[n]) for n in ns}
rng = np.random.default_rng(7)
def boot(n, keys, nb=200):
    x, z, cov = prep[n]; G = len(x); out = []
    for _ in range(nb):
        idx = rng.integers(0, G, G)
        cx = x[idx]; cz = z[idx]; cc = {k: v[idx] for k, v in cov.items()}
        out.append(decompose(cx, cz, cc, keys))
    return out

res = {}
for name, keys in SETS.items():
    print("\n=== covariate set", name, keys)
    print("  n     G   kappa   se    D_A    D_B   rhoE    R2r    R2p   kmin   gap   corr")
    res[name] = {}
    for n in ns:
        x, z, cov = prep[n]
        d = decompose(x, z, cov, keys)
        bs = boot(n, keys) if n <= 33 else boot(n, keys, 120)
        se = {k: float(np.std([b[k] for b in bs], ddof=1)) for k in ("kappa", "A", "B", "rhoE", "R2r", "R2p", "kmin", "gap")}
        res[name][n] = dict(d, se=se, G=len(x))
        print("  %2d %5d %.4f %.4f %.4f %.4f %+.3f %.3f %.3f %.4f %+.3f %+.3f" % (
            n, len(x), d["kappa"], se["kappa"], 1 - abs(d["A"]), abs(d["B"]), d["rhoE"], d["R2r"], d["R2p"], d["kmin"], d["gap"], d["corr"]))
    xs = []; ys = []; es = []
    for n in ns:
        d = res[name][n]
        if d["kappa"] <= 0 or d["se"]["kappa"] <= 0: continue
        xs.append(math.log(n)); ys.append(math.log(d["kappa"])); es.append(min(max(d["se"]["kappa"]/d["kappa"], 0.02), 1.0))
    if len(xs) >= 4:
        X = np.column_stack([np.ones(len(xs)), np.array(xs)]); W = 1/np.array(es)**2
        c = np.linalg.solve(X.T @ (W[:, None]*X), X.T @ (W*np.array(ys)))
        covm = np.linalg.inv(X.T @ (W[:, None]*X)); chis = float(np.sum(W*(np.array(ys) - X @ c)**2))
        print("  WLS: kappa exponent %+0.3f +- %.3f  chi2 %.1f/%d" % (c[1], math.sqrt(covm[1, 1]), chis, len(xs) - 2))
        res[name]["fit"] = dict(exp=float(c[1]), se=float(math.sqrt(covm[1, 1])), chi2=chis, dof=len(xs) - 2, npts=len(xs))
json.dump({k: {str(kk): vv for kk, vv in v.items()} for k, v in res.items()}, open("logs/r1634b_ext.json", "w"))
print("\nsaved logs/r1634b_ext.json")
