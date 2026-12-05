# -*- coding: utf-8 -*-
# r1625w_tokens.py : build all text tokens for R1625 from the computed logs
import json, glob, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")

main = json.load(open("logs/r1625z_main.json", encoding="utf-8"))
T = {}
by = {r["n"]: r for r in main}

def frow(r):
    return ("n=%d（G=%d）EX=%.1f、exc=%+.5f±%.5f、C1=%.4f、Cpf=%.4f、Can=%.4f、f_an=%.4f、own_an=%+.5f"
            % (r["n"], r["G"], r["EX"], r["exc"], r["se"], r["C1"], r["Cpf"], r["Can"], r["f_an"], r["own_an"]))
for n, r in by.items():
    T["ROW%d" % n] = frow(r)

# constants block
CanA = np.array([r["Can"] for r in main]); CanSEA = np.array([r["sean"] * math.sqrt(r["n"]) for r in main])
idx21 = [i for i, r in enumerate(main) if r["n"] >= 21]
Can = CanA[idx21]; CanSE = CanSEA[idx21]
w = 1 / CanSE ** 2
T["CAN"] = "%.4f" % float((w * Can).sum() / w.sum())
T["CANSE"] = "%.4f" % float(1 / math.sqrt(w.sum()))
T["CANCHI"] = "%.1f/%d" % (float((w * (Can - (w * Can).sum() / w.sum()) ** 2).sum()), len(Can) - 1)
C1 = np.array([r["C1"] for r in main]); C1SE = np.array([r["se1"] * math.sqrt(r["n"]) for r in main])
w1 = 1 / C1SE ** 2; m1 = float((w1 * C1).sum() / w1.sum())
T["C1"] = "%.4f" % m1; T["C1SE"] = "%.4f" % float(1 / math.sqrt(w1.sum()))
T["C1CHI"] = "%.1f/%d" % (float((w1 * (C1 - m1) ** 2).sum()), len(C1) - 1)
CPF = np.array([r["Cpf"] for r in main]); CPFSE = np.array([r["sepf"] * math.sqrt(r["n"]) for r in main])
wc = 1 / CPFSE ** 2; mc = float((wc * CPF).sum() / wc.sum())
T["CPF"] = "%.4f" % mc; T["CPFSE"] = "%.4f" % float(1 / math.sqrt(wc.sum()))
T["CPFCHI"] = "%.1f/%d" % (float((wc * (CPF - mc) ** 2).sum()), len(CPF) - 1)
for lab, cond, arr, arr2 in (("LO", lambda r: r["n"] <= 39, C1, C1SE), ("HI", lambda r: r["n"] >= 42, C1, C1SE)):
    idx = [i for i, r in enumerate(main) if cond(r)]
    if len(idx) >= 2:
        ww = 1 / arr2[idx] ** 2; T["C1" + lab] = "%.4f" % float((ww * arr[idx]).sum() / ww.sum())
        T["C1" + lab + "SE"] = "%.4f" % float(1 / math.sqrt(ww.sum()))
idx = [i for i, r in enumerate(main) if r["n"] >= 42]
if len(idx) >= 2:
    ww = 1 / CPFSE[idx] ** 2; T["CPFHI"] = "%.4f" % float((ww * CPF[idx]).sum() / ww.sum())
    jdx = [i for i in idx21 if main[i]["n"] >= 42]
    if len(jdx) >= 2:
        ww = 1 / CanSEA[jdx] ** 2; mh = float((ww * CanA[jdx]).sum() / ww.sum()); sh = float(1 / math.sqrt(ww.sum()))
        T["CANHI"] = "%.4f" % mh; T["CANHISE"] = "%.4f" % sh; T["CANHISIG"] = "%.1f" % ((mh - 0.8073) / sh)

# D anatomy + hypothesis A residuals
lines = []
resid = {}
for r in main:
    sn = math.sqrt(r["n"]); D = r["exc"] * sn
    own = r["own_an"] * sn; cr = r["cross13"] * sn
    pred = 0.8073 * r["f_an"] ** 2 + cr + r["C1"] * r["f_c1"] ** 2
    # rest term measured
    rest = D - own - cr - r["C1"] * r["f_c1"] ** 2
    pred += rest
    resid[r["n"]] = D - pred
    lines.append("n=%d：D=%.4f、own_an·√n=%.4f、cross13·√n=%.4f、C1 f_1²=%.4f、Can=%.4f、余项=%+.4f；A 预言 D=%.4f（差 %+.4f）"
                 % (r["n"], D, own, cr, r["C1"] * r["f_c1"] ** 2, r["Can"], rest, pred, D - pred))
T["DROWS"] = "；".join(lines)
for n in (42, 45, 48):
    if n in resid:
        T["DIF%d" % n] = "%+.4f" % resid[n]
        T["DIFPCT%d" % n] = "%+.1f%%" % (100 * resid[n] / (by[n]["exc"] * math.sqrt(n)))

# per-run detail
for n in (42, 45, 48):
    runs = []
    for path in sorted(glob.glob("logs/r1624a_far*.json")):
        try: data = json.load(open(path, encoding="utf-8"))
        except Exception: continue
        for r in data:
            if r["n"] != n or r["d"] != 4: continue
            c = np.array(r["pg"]["cnt"], float); N = c.sum(axis=1); EX = N.mean()
            an = c[:, 2]; ra = float((an ** 2).mean() / an.mean() ** 2)
            exc = float((N ** 2).mean() / EX ** 2 - 1)
            runs.append("G=%d exc=%+.5f Can=%.3f" % (r["G"], exc, (ra - 1) * math.sqrt(n)))
    T["RUN%d" % n] = "；".join(runs) if runs else "（无）"

# trim / median table
tr = {}
for path in sorted(glob.glob("logs/r1625h_n*.json")):
    pass
try:
    for n in range(12, 50, 3):
        p = "logs/r1625h_n%02d.json" % n
        try: d = json.load(open(p, encoding="utf-8"))
        except Exception: continue
        tr[n] = d
except Exception: pass
tlines = []
for n in sorted(tr):
    d = tr[n]; sn = math.sqrt(n)
    tlines.append("n=%d：Can 全样 %.3f / 批中位 %.3f / trim5%% %.3f；C1 全样 %.3f / trim5%% %.3f"
                  % (n, (d["full"]["an"] - 1) * sn, (d["med"]["an"] - 1) * sn, (d["tr5"]["an"] - 1) * sn,
                     (d["full"]["c1"] - 1) * sn, (d["tr5"]["c1"] - 1) * sn))
T["TRIMROWS"] = "；".join(tlines)

print(json.dumps({k: (v if isinstance(v,str) else v) for k,v in T.items()}, ensure_ascii=False, indent=1))
