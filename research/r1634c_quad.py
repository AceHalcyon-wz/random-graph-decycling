import json, glob, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

def load_rows():
    rows = {}
    for pat in ("logs/r1632b_d4_n*.json", "logs/r1634a_d4_n*.json"):
        for p in sorted(glob.glob(pat)):
            try: d = json.load(open(p))
            except Exception: continue
            for run in (d if isinstance(d, list) else [d]):
                if not (isinstance(run, dict) and run.get("rows")): continue
                rows.setdefault(int(run["n"]), []).extend(run["rows"])
    return rows

def prepare(rows):
    R = [r for r in rows if r["X_raw"] > 1 and r["X_pf"] >= 1]
    x = np.log(np.array([r["X_raw"] for r in R], float))
    z = np.log(np.array([r["X_pf"] for r in R], float)) - x
    cov = {k: np.array([r[k] for r in R], float) for k in ("T3","T4","T5","T6","K4","BF","lam2","lamn")}
    return x, z, cov

BASE = ("T3","T4","T5","T6","lamn")
def design(cov, keys, quad=False):
    cols = []
    raw = {}
    for k in keys:
        v = cov[k]
        if k in ("T6","K4","BF"): v = np.log(np.maximum(v, 1e-9))
        raw[k] = v
        cols.append((v - v.mean())/v.std())
    if quad:
        for k in keys:
            for l in keys:
                if l < k: continue
                cols.append(raw[k]*raw[l] if False else ((raw[k]-raw[k].mean())/raw[k].std())*((raw[l]-raw[l].mean())/raw[l].std()))
    A = np.column_stack([np.ones(len(x0_ref[0]))] + cols) if False else np.column_stack([np.ones(len(cols[0]))] + cols)
    return A

def ols(A, y):
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return c, y - A @ c

def corr(a, b):
    return float(np.corrcoef(a, b)[0,1])

def report(name, x, z, cov, keys, quad=False):
    A = design(cov, keys, quad)
    _, er = ols(A, x); _, ep = ols(A, z)
    R2r = 1 - np.var(er, ddof=1)/np.var(x, ddof=1); R2p = 1 - np.var(ep, ddof=1)/np.var(z, ddof=1)
    rho = corr(er, ep); cL = corr(A @ ols(A, x)[0], A @ ols(A, z)[0])
    B = math.sqrt(max(1-R2r,0)*max(1-R2p,0))*rho
    k = 1 - abs(corr(x, z))
    return dict(R2r=float(R2r), R2p=float(R2p), rho=rho, B=float(B), kappa=float(k), corrL=float(cL))

def oof(name, x, z, cov, keys, quad=False, reps=40, folds=5):
    A = design(cov, keys, quad); G = len(x); rng = np.random.default_rng(11)
    rs, rp = [], []
    for _ in range(reps):
        perm = rng.permutation(G); er = np.empty(G); ep = np.empty(G)
        for f in range(folds):
            te = perm[f::folds]; tr = np.setdiff1d(perm, te)
            cr = ols(A[tr], x[tr]); cp = ols(A[tr], z[tr])
            er[te] = x[te] - A[te] @ cr[0]; ep[te] = z[te] - A[te] @ cp[0]
        rs.append(er); rp.append(ep)
    rhos = [corr(a, b) for a, b in zip(rs, rp)]
    R2s = [(1 - np.var(a)/np.var(x, ddof=1), 1 - np.var(b)/np.var(z, ddof=1)) for a, b in zip(rs, rp)]
    return float(np.mean(rhos)), float(np.std(rhos, ddof=1)), float(np.mean([r[0] for r in R2s])), float(np.mean([r[1] for r in R2s]))

rows = load_rows(); ns = sorted(rows); prep = {n: prepare(rows[n]) for n in ns}
print("n   G    | T+6l: R2r  R2p  rhoE   |B|    | QUAD(5+5+15): R2r  R2p  rhoE   |B|   | OOF T+6l rhoE  OOF QUAD rhoE")
res = {}
for n in ns:
    x, z, cov = prep[n]
    a = report("lin", x, z, cov, BASE, False)
    b = report("quad", x, z, cov, BASE, True)
    oa = oof("lin", x, z, cov, BASE, False, 40 if n <= 42 else 20)
    ob = oof("quad", x, z, cov, BASE, True, 40 if n <= 42 else 20)
    res[n] = dict(lin=a, quad=b, oof_lin=dict(rho=oa[0], se=oa[1], R2r=oa[2], R2p=oa[3]),
                  oof_quad=dict(rho=ob[0], se=ob[1], R2r=ob[2], R2p=ob[3]), G=len(x))
    print("%2d %5d |      %.3f %.3f %+.3f %.4f |              %.3f %.3f %+.3f %.4f |  %+.3f+-%.3f   %+.3f+-%.3f" % (
        n, len(x), a["R2r"], a["R2p"], a["rho"], abs(a["B"]), b["R2r"], b["R2p"], b["rho"], abs(b["B"]), oa[0], oa[1], ob[0], ob[1]))
json.dump({str(k): v for k, v in res.items()}, open("logs/r1634c_quad.json","w"))
print("saved logs/r1634c_quad.json")
