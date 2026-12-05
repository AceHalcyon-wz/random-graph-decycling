# -*- coding: utf-8 -*-
"""gen_r1635.py : build the four blocks of R1635 (interventional swap-trajectory experiment)."""
import json, sys, re, glob
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
BT = chr(96)
D = json.load(open("logs/r1635_auto.json"))
NS = [24, 30, 36, 42, 45]
R = {int(k): v for k, v in D["rows"].items()}
X = {int(k): v for k, v in D["xs"].items()}

def pm(x, se, p=4):
    return ("%+." + str(p) + "f\\pm%." + str(p) + "f") % (x, se)
def f4(x):
    return "%+0.4f" % x
def L(f, n=None):
    return ", ".join(f(n) for n in (NS if n is None else n))

rows = []
for n in NS:
    r = R[n]; xs = X[n]["xs"]
    rows.append("| $%d$ | $%d$ | $%s$ | $%s$ | $%s$ | $%s$ | $%s$ | $%s$ |" % (
        n, r["graphs"],
        pm(r["tot"]["pf"][0], r["tot"]["pf"][1]), f4(xs["pf"]["single"]),
        pm(r["tot"]["raw"][0], r["tot"]["raw"][1]), f4(xs["raw"]["single"]),
        pm(r["tot"]["p"][0], r["tot"]["p"][1]), f4(xs["p"]["single"])))
TBL = "\n".join([r"| $n$ | $G$ | 因果：净 $X_{\mathrm{pf}}$ | 横截面：净 | 因果：计数 $X_{\mathrm{raw}}$ | 横截面：计数 | 因果：过滤 $p$ | 横截面：过滤 |",
                 "| --- | --- | --- | --- | --- | --- | --- | --- |"] + rows)

rawc = [R[n]["tot"]["raw"][0] for n in NS]; netc = [R[n]["tot"]["pf"][0] for n in NS]; pc = [R[n]["tot"]["p"][0] for n in NS]
rawx = [X[n]["xs"]["raw"]["single"] for n in NS]; netx = [X[n]["xs"]["pf"]["single"] for n in NS]; px = [X[n]["xs"]["p"]["single"] for n in NS]
IDENT = "；".join("$(%+0.4f)+(%+0.4f)=%+0.4f$" % (rawc[i], pc[i], rawc[i] + pc[i]) for i in range(3))
LAMW = [R[n]["pc"]["raw"][0][2] for n in NS]; LAMX = [X[n]["xs"]["raw"]["par"][2] for n in NS]
T4W = [R[n]["pc"]["raw"][0][1] for n in NS]; T4X = [X[n]["xs"]["raw"]["par"][1] for n in NS]
RWP = [R[n]["par"]["raw"][0] for n in NS]; RXP = [X[n]["xs"]["raw"]["par"][0] for n in NS]
PFP = [R[n]["par"]["pf"][0] for n in NS]; PXP = [X[n]["xs"]["pf"]["par"][0] for n in NS]
PP = [R[n]["par"]["p"][0] for n in NS]; PXP2 = [X[n]["xs"]["p"]["par"][0] for n in NS]
LAMINF = [100 * (LAMX[i] / LAMW[i] - 1) for i in range(len(NS))]
PROBE_V = {24: 4.054, 30: 4.249, 36: 4.170, 42: 4.154}
PROBE_E = {24: 0.04245, 30: 0.03735, 36: 0.03500, 42: 0.03093, 45: 0.02788}
OBS_A = {24: 0.0845, 30: 0.0802, 36: 0.0813, 42: 0.0788}
csh = [100 * netc[NS.index(n)] ** 2 * PROBE_V[n] / PROBE_E[n] for n in (24, 30, 36, 42)]
osh = [100 * OBS_A[n] ** 2 * PROBE_V[n] / PROBE_E[n] for n in (24, 30, 36, 42)]
b24 = D["bin"]["24"]["bb"]; b36 = D["bin"]["36"]["bb"]
BIN24 = "、".join("%+d:%+0.4f" % (v, m) for v, cnt, m, se, mr in b24)
PERU24 = "、".join("%+0.4f" % (m / abs(v)) for v, cnt, m, se, mr in b24 if v != 0)
PERU36 = "、".join("%+0.4f" % (m / abs(v)) for v, cnt, m, se, mr in b36 if v != 0)
# long-trajectory control (n=30, steps=200, 64 graphs)
LT = []
for p in sorted(glob.glob("logs/r1639a_d4_n30s*.json")):
    d = json.load(open(p))
    if d.get("steps") != 200: continue
    for r in d["rows"]: r["tag"] = p
    LT.extend(d["rows"])
def oneslope(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    return float(np.cov(x, y, ddof=1)[0, 1] / np.var(x, ddof=1))
g = {}
for r in LT: g.setdefault((r["tag"], r["gi"]), []).append(r)
lt = {"pf": [], "raw": [], "p": []}
for k, tr in g.items():
    tr = sorted(tr, key=lambda r: r["st"]); tr = [r for r in tr if r["Xpf"] >= 1]
    if len(tr) < 6: continue
    T3 = np.array([r["T3"] for r in tr], float); lpf = np.log([r["Xpf"] for r in tr]); lraw = np.log([r["Xr"] for r in tr])
    lt["pf"].append(oneslope(np.diff(T3), np.diff(lpf)))
    lt["raw"].append(oneslope(np.diff(T3), np.diff(lraw)))
    lt["p"].append(oneslope(np.diff(T3), np.diff(lpf) - np.diff(lraw)))
LONG = dict(pf=np.mean(lt["pf"]), raw=np.mean(lt["raw"]), p=np.mean(lt["p"]), G=len(lt["pf"]),
            sep=np.std(lt["pf"], ddof=1) / np.sqrt(len(lt["pf"])))
rspread = 100 * (max(rawc) - min(rawc)) / np.mean(rawc)
fgrow = 100 * (pc[3] / pc[0] - 1)
ndecl = 100 * (netc[4] / netc[0] - 1)
a2ratio = 100 * ((netc[4] / netc[0]) ** 2 - 1)
excratio = 100 * (PROBE_E[45] / PROBE_E[24] - 1)
T = {
 "@TBL@": TBL,
 "@NETC@": L(rawc and (lambda n: netc[NS.index(n)]), None) if False else ", ".join("%+0.4f" % v for v in netc),
 "@NETX@": ", ".join("%+0.4f" % v for v in netx),
 "@RAWC@": ", ".join("%+0.4f" % v for v in rawc),
 "@RAWX@": ", ".join("%+0.4f" % v for v in rawx),
 "@PC@": ", ".join("%+0.4f" % v for v in pc),
 "@PX@": ", ".join("%+0.4f" % v for v in px),
 "@IDENT@": IDENT,
 "@RSPREAD@": "%.1f" % abs(rspread),
 "@FGROW@": "%d" % round(fgrow),
 "@NDECL@": "%d" % round(abs(ndecl)),
 "@A2R@": "%d" % round(abs(a2ratio)),
 "@EXCR@": "%d" % round(abs(excratio)),
 "@PFW@": ", ".join("%+0.4f" % v for v in PFP),
 "@PFX@": ", ".join("%+0.4f" % v for v in PXP),
 "@RWP@": ", ".join("%+0.4f" % v for v in RWP),
 "@RXP@": ", ".join("%+0.4f" % v for v in RXP),
 "@PP@": ", ".join("%+0.4f" % v for v in PP),
 "@PXP@": ", ".join("%+0.4f" % v for v in PXP2),
 "@T4W@": ", ".join("%+0.4f" % v for v in T4W),
 "@T4X@": ", ".join("%+0.4f" % v for v in T4X),
 "@LAMW@": ", ".join("%+0.4f" % v for v in LAMW),
 "@LAMX@": ", ".join("%+0.4f" % v for v in LAMX),
 "@LAMMIN@": "%d" % round(min(LAMINF)),
 "@LAMMAX@": "%d" % round(max(LAMINF)),
 "@CSH@": ", ".join("%.1f" % v for v in csh),
 "@OSH@": ", ".join("%.1f" % v for v in osh),
 "@BIN24@": BIN24,
 "@PERU24@": PERU24,
 "@PERU36@": PERU36,
 "@LONGPF@": "%+0.4f" % LONG["pf"], "@LONGRW@": "%+0.4f" % LONG["raw"], "@LONGP@": "%+0.4f" % LONG["p"],
 "@LONGG@": "%d" % LONG["G"], "@LONGLEN@": "%d" % len(LT),
}
print("n=24 vT3 %.3f exc %.5f | n=45 vT3 %.3f exc %.5f" % (X[24]["vT3"], X[24]["exc"], X[45]["vT3"], X[45]["exc"]))
print("LONG", LONG)
print("rspread %.1f fgrow %d ndecl %d a2 %d excr %d" % (rspread, fgrow, ndecl, a2ratio, excratio))
print("csh", ["%.1f" % v for v in csh]); print("osh", ["%.1f" % v for v in osh])
json.dump(T, open("logs/r1635_tok.json", "w"))
print("tokens written")
