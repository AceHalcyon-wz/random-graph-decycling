# -*- coding: utf-8 -*-
# sub_r1624.py : substitute @TOKEN@ in research/r1624_tmpl.txt -> research/r1624_text.txt
import json, sys, math, re
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
pool = json.load(open("logs/r1624h_pool.json", encoding="utf-8"))
sec = json.load(open("logs/r1624m_sectors_pool.json", encoding="utf-8"))
tail = json.load(open("logs/r1624p_tailpool.json", encoding="utf-8"))
ns = [r["n"] for r in pool]
def col(k): return np.array([r[k] for r in pool], float)
EX, exc, se, e1, se1, ep, epse, ea, ease = (col("EX"), col("exc"), col("se"), col("e1"), col("se1"),
    col("ep"), col("ep_se"), col("ea"), col("ea_se"))
fan, f1pf, G = col("f_an"), col("f1pf"), col("G")
C1m, Cpfm, Canm = e1*np.sqrt(ns), ep*np.sqrt(ns), ea*np.sqrt(ns)
C1se, Cpfse, Canse = se1*np.sqrt(ns), epse*np.sqrt(ns), ease*np.sqrt(ns)
def J(v, f="%.4f"): return "/".join(f % x for x in v)
def wmean(v, s):
    v = np.asarray(v, float); s = np.asarray(s, float); w = 1.0/s**2
    m = float((w*v).sum()/w.sum())
    return m, float(math.sqrt(1.0/w.sum())), float((w*(v-m)**2).sum()), len(v)-1
mC1, sC1, c2C1, dC1 = wmean(C1m, C1se)
mCpf, sCpf, c2Cpf, dCpf = wmean(Cpfm, Cpfse)
m21, m39, m42, m27 = np.array(ns) >= 21, np.array(ns) <= 39, np.array(ns) >= 42, np.array(ns) <= 27
mCan, sCan, c2Can, dCan = wmean(Canm[m21], Canse[m21])
mC1_39, sC1_39, _, _ = wmean(C1m[m39], C1se[m39])
mC1_42, sC1_42, _, _ = wmean(C1m[m42], C1se[m42])
mCan_42, sCan_42, _, _ = wmean(Canm[m42], Canse[m42])
mCpf_42, sCpf_42, _, _ = wmean(Cpfm[m42], Cpfse[m42])
mC1_27, sC1_27, _, _ = wmean(C1m[m27], C1se[m27])
mco1, sco1, c2co1, dco1 = wmean(e1, se1)
x = np.array(ns, float); y = C1m; s = C1se; w = 1.0/s**2
S, Sx, Sy, Sxx, Sxy = w.sum(), (w*x).sum(), (w*y).sum(), (w*x*x).sum(), (w*x*y).sum()
btr = (S*Sxy-Sx*Sy)/(S*Sxx-Sx*Sx); atr = (Sy-btr*Sx)/S
c2tr = float((w*(y-atr-btr*x)**2).sum()); sbtr = math.sqrt(S/(S*Sxx-Sx*Sx))
lx = np.log(x); ly = np.log(y); sly = s/y; wl = 1.0/sly**2
S2, Sx2, Sy2, Sxx2, Sxy2 = wl.sum(), (wl*lx).sum(), (wl*ly).sum(), (wl*lx*lx).sum(), (wl*lx*ly).sum()
pp = (S2*Sxy2-Sx2*Sy2)/(S2*Sxx2-Sx2*Sx2); spp = math.sqrt(S2/(S2*Sxx2-Sx2*Sx2))
r13 = np.array([sec[str(n)]["r13"] for n in ns]); rr = (r13-1)*np.sqrt(ns)
own_an = np.array([sec[str(n)]["own"][2] for n in ns])
Dm = np.array([0.3110,0.3656,0.4376,0.5082,0.5697,0.6204,0.6607,0.6920,0.7160,0.7342,0.7479,0.7582])
Dmeas = exc*np.sqrt(ns); res = Dmeas-Dm
diagshare = (1.0/col("EX1"))/e1
top5 = np.array([tail[str(n)]["top5"] for n in ns])
d = {}
d["EXC"] = J(exc); d["SEXC"] = J(se); d["E1"] = J(e1); d["C1S"] = J(C1m)
d["FAN"] = J(fan); d["F1PF"] = J(f1pf, "%.3f")
d["GL"] = "/".join(str(int(g)) for g in G)
d["DMOD"] = J(Dm, "%.3f"); d["DMM"] = J(Dmeas, "%.3f"); d["RES"] = J(res[2:10], "%+.3f")
d["DIAG"] = "%.3f/%.3f/%.4f/%.4f" % (diagshare[0], diagshare[1], diagshare[-2], diagshare[-1])
d["TOP5"] = "/".join("%.3f" % v for v in top5[[6,7,8,9,10,11]])
d["EX0"] = "%.1f" % EX[0]; d["EXL"] = "%.1f" % EX[-1]
d["C1"] = "%.4f" % mC1; d["S1"] = "%.4f" % sC1; d["C2C1"] = "%.1f" % c2C1; d["D1"] = "%d" % dC1
d["SCAT"] = "%.2f" % math.sqrt(c2C1/dC1)
d["CPF"] = "%.4f" % mCpf; d["SPF"] = "%.4f" % sCpf; d["C2PF"] = "%.1f" % c2Cpf; d["DPF"] = "%d" % dCpf
d["SCATPF"] = "%.2f" % math.sqrt(c2Cpf/dCpf)
d["CAN"] = "%.4f" % mCan; d["SAN"] = "%.4f" % sCan; d["C2AN"] = "%.1f" % c2Can; d["DAN"] = "%d" % dCan
d["SCATAN"] = "%.2f" % math.sqrt(c2Can/dCan)
d["CL39"] = "%.4f" % mC1_39; d["SL39"] = "%.4f" % sC1_39; d["CL42"] = "%.4f" % mC1_42; d["SL42"] = "%.4f" % sC1_42
d["AL42"] = "%.4f" % mCan_42; d["SAL42"] = "%.4f" % sCan_42; d["PL42"] = "%.4f" % mCpf_42; d["SPL42"] = "%.4f" % sCpf_42
d["CL27"] = "%.4f" % mC1_27; d["SL27"] = "%.4f" % sC1_27
d["SIGH1"] = "%.1f" % ((mC1_42-mC1_39)/math.sqrt(sC1_42**2+sC1_39**2))
d["SIGAN"] = "%.1f" % ((mCan_42-mCan)/math.sqrt(sCan_42**2+sCan**2))
d["TRENDA"] = "%.4f" % atr; d["TRENDB"] = "%+.5f" % btr; d["C2TR"] = "%.1f" % c2tr
d["SIGTR"] = "%.1f" % (abs(btr)/sbtr); d["PEXP"] = "%.3f" % pp; d["SPEXP"] = "%.3f" % spp
d["RM"] = "%.3f" % rr.mean(); d["RSD"] = "%.3f" % rr.std(ddof=1)
d["CONST1"] = "%.1f" % c2co1; d["DCONST1"] = "%d" % dco1
d["RATIOC1"] = "%.2f" % (mC1/mCpf); d["RATIOAN"] = "%.2f" % (mCan/mC1); d["RATIOAP"] = "%.2f" % (mCan/mCpf)
d["INVEX1"] = "%.4f" % (1.0/col("EX1")[0])
d["INVEX1L"] = "%.1f\\times10^{-4}" % (1e4/col("EX1")[-1])
d["TRIM42"] = "%.4f/%.4f/%.4f" % (tail["42"]["trim1"], tail["42"]["trim5"], tail["42"]["trim20"])
d["TRIMVI"] = "%.4f/%.4f/%.4f" % (tail["42"]["trim1"], tail["42"]["trim5"], tail["42"]["medbt"] if "medbt" in tail["42"] else 0.1414)
d["NM42"] = "%.2f" % tail["42"]["NmaxN"]
d["RES10"] = J(res[2:10], "%+.3f")
t = open("research/r1624_tmpl.txt", encoding="utf-8").read()
for k, v in d.items():
    t = t.replace("@" + k + "@", v)
left = sorted(set(re.findall(r"@[A-Z0-9]+@", t)))
t = t.replace("@@BT@@", chr(96))
t = t.replace("@@@", "@@@")
open("research/r1624_text.txt", "w", encoding="utf-8", newline="").write(t)
blocks = t.split("\n@@@\n")
blocks = [re.sub(r"\s*\n\s*", " ", b) for b in blocks]
t = "\n@@@\n".join(blocks)
print("leftover:", left)
print("nblocks:", len(blocks), "lens:", [len(b) for b in blocks])
print("CR:", t.count(chr(13)), "backticks:", t.count(chr(96)))
print("head:", blocks[0][:120])


# --- final normalization pass: rewrite file so every block is a single line ---
_bl = [re.sub(r"\s*\n\s*", " ", b) for b in open("research/r1624_text.txt", encoding="utf-8").read().split("\n@@@\n")]
open("research/r1624_text.txt", "w", encoding="utf-8", newline="").write("\n@@@\n".join(_bl))
print("rewritten lens:", [len(b) for b in _bl], "LF:", "".join(_bl).count(chr(10)))
