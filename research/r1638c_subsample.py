import json, glob, math, sys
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
                rows.setdefault(int(run["n"]), []).extend(run["rows"])
    return rows

def prepare(rows):
    R = [r for r in rows if r["X_raw"] > 1 and r["X_pf"] >= 1]
    x = np.log(np.array([r["X_raw"] for r in R], float))
    z = np.log(np.array([r["X_pf"] for r in R], float)) - x
    cov = {k: np.array([r[k] for r in R], float) for k in ("T3","T4","T5","T6","K4","BF","lam2","lamn")}
    return x, z, cov

def design(cov, keys):
    cols = [np.ones(len(cov["T3"]))]
    for k in keys: cols.append(np.log(np.maximum(cov[k], 1e-9)) if k in ("T6","K4","BF") else cov[k])
    return np.column_stack(cols)

def r2(y, res): return 1.0 - float(np.var(res, ddof=1)) / float(np.var(y, ddof=1))

def decompose(x, z, cov, keys):
    A = design(cov, keys)
    cr, er = np.linalg.lstsq(A, x, rcond=None)[0], x - A @ np.linalg.lstsq(A, x, rcond=None)[0]
    cp, ep = np.linalg.lstsq(A, z, rcond=None)[0], z - A @ np.linalg.lstsq(A, z, rcond=None)[0]
    R2r, R2p = r2(x, er), r2(z, ep)
    rhoE = float(np.corrcoef(er, ep)[0,1])
    corrL = float(np.corrcoef(A @ cr, A @ cp)[0,1])
    g = math.sqrt(max(R2r,0))*math.sqrt(max(R2p,0))
    corr = float(np.corrcoef(x, z)[0,1])
    return dict(corr=corr, kappa=1-abs(corr), R2r=R2r, R2p=R2p, rhoE=rhoE, corrL=corrL, g=g,
                P=1-g, Q=g*(1-abs(corrL)), B=math.sqrt(max(1-R2r,0))*math.sqrt(max(1-R2p,0))*rhoE,
                AB=math.sqrt(max(R2r,0))*math.sqrt(max(R2p,0))*corrL)

SETS = {"T+6l": ("T3","T4","T5","T6","lamn"),
        "ALL":  ("T3","T4","T5","T6","K4","BF","lam2","lamn")}
rows = load_rows()
print("available:", {n: len(rows[n]) for n in sorted(rows)})
rng = np.random.default_rng(20261024)
MS = [24, 32, 48, 64, 96, 128, 200, 400]
REPS = 80
out = {}
for n in (36, 39, 42, 45, 51):
    if n not in rows: continue
    x, z, cov = prepare(rows[n]); G = len(x)
    full = {k: decompose(x, z, cov, v) for k, v in SETS.items()}
    out[n] = dict(G=G, full=full, subs={})
    print("\n=== n=%d  G=%d"%(n, G))
    print("full: kappa=%.4f  |A|=%.4f |B|=%.4f  R2r=%.4f R2p=%.4f |corrL|=%.4f  P=%.4f Q=%.4f  g=%.4f" % (
        full["ALL"]["kappa"], abs(full["ALL"]["AB"]), full["ALL"]["B"], full["ALL"]["R2r"], full["ALL"]["R2p"],
        abs(full["ALL"]["corrL"]), full["ALL"]["P"], full["ALL"]["Q"], full["ALL"]["g"]))
    print(" m    kappa   R2r    R2p   |corrL|  P      Q      |B|    g     (ALL set, mean+-sd over %d subsamples)"%REPS)
    for m in MS:
        if m >= G: continue
        acc = {k: [] for k in ("kappa","R2r","R2p","cl","P","Q","B","g")}
        for _ in range(REPS):
            idx = rng.choice(G, size=m, replace=False)
            cv = {k: v[idx] for k, v in cov.items()}
            d = decompose(x[idx], z[idx], cv, SETS["ALL"])
            acc["kappa"].append(d["kappa"]); acc["R2r"].append(d["R2r"]); acc["R2p"].append(d["R2p"])
            acc["cl"].append(abs(d["corrL"])); acc["P"].append(d["P"]); acc["Q"].append(d["Q"])
            acc["B"].append(abs(d["B"])); acc["g"].append(d["g"])
        rec = {k: dict(mean=float(np.mean(v)), sd=float(np.std(v, ddof=1))) for k, v in acc.items()}
        out[n]["subs"][m] = rec
        print("%4d  %.4f  %.4f %.4f  %.4f  %.4f %.4f  %.4f  %.4f" % (m, rec["kappa"]["mean"], rec["R2r"]["mean"],
              rec["R2p"]["mean"], rec["cl"]["mean"], rec["P"]["mean"], rec["Q"]["mean"], rec["B"]["mean"], rec["g"]["mean"]))
        print("      sd: kappa %.4f  R2r %.4f R2p %.4f  cl %.4f  P %.4f Q %.4f" % (rec["kappa"]["sd"], rec["R2r"]["sd"],
              rec["R2p"]["sd"], rec["cl"]["sd"], rec["P"]["sd"], rec["Q"]["sd"]))
json.dump(out, open("logs/r1638c_subsample.json","w"))
print("\nsaved logs/r1638c_subsample.json")
