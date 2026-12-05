# -*- coding: utf-8 -*-
# gen_r1624_text.py : build research/r1624_text.txt (4 blocks) from pooled JSONs.
import json, sys, math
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
trim = np.array([tail[str(n)]["trim1"] for n in ns]); med = col("medbt")
C1m = e1 * np.sqrt(ns); Cpfm = ep * np.sqrt(ns); Canm = ea * np.sqrt(ns)
C1se = se1 * np.sqrt(ns); Cpfse = epse * np.sqrt(ns); Canse = ease * np.sqrt(ns)
def J(v, f="%.4f"): return "/".join(f % x for x in v)
def wmean(v, s):
    v = np.asarray(v, float); s = np.asarray(s, float); w = 1.0 / s ** 2
    m = float((w * v).sum() / w.sum())
    return m, float(math.sqrt(1.0 / w.sum())), float((w * (v - m) ** 2).sum()), len(v) - 1
mC1, sC1, c2C1, dC1 = wmean(C1m, C1se)
mCpf, sCpf, c2Cpf, dCpf = wmean(Cpfm, Cpfse)
m21 = np.array(ns) >= 21; m39 = np.array(ns) <= 39; m42 = np.array(ns) >= 42; m27 = np.array(ns) <= 27
mCan, sCan, c2Can, dCan = wmean(Canm[m21], Canse[m21])
mC1_39, sC1_39, c2C1_39, _ = wmean(C1m[m39], C1se[m39])
mC1_42, sC1_42, c2C1_42, dC1_42 = wmean(C1m[m42], C1se[m42])
mCan_42, sCan_42, c2Can_42, _ = wmean(Canm[m42], Canse[m42])
mCpf_42, sCpf_42, c2Cpf_42, _ = wmean(Cpfm[m42], Cpfse[m42])
mC1_27, sC1_27, _, _ = wmean(C1m[m27], C1se[m27])
mco1, sco1, c2co1, dco1 = wmean(e1, se1)
x = np.array(ns, float); y = C1m; s = C1se; w = 1.0/s**2
S, Sx, Sy, Sxx, Sxy = w.sum(), (w*x).sum(), (w*y).sum(), (w*x*x).sum(), (w*x*y).sum()
btr = (S*Sxy - Sx*Sy)/(S*Sxx - Sx*Sx); atr = (Sy - btr*Sx)/S
c2tr = float((w*(y-atr-btr*x)**2).sum()); sbtr = math.sqrt(S/(S*Sxx - Sx*Sx))
# log-log exponent for C1
lx = np.log(x); ly = np.log(y); sly = s / y; wl = 1.0/sly**2
S2, Sx2, Sy2, Sxx2, Sxy2 = wl.sum(), (wl*lx).sum(), (wl*ly).sum(), (wl*lx*lx).sum(), (wl*lx*ly).sum()
pp = (S2*Sxy2 - Sx2*Sy2)/(S2*Sxx2 - Sx2*Sx2); spp = math.sqrt(S2/(S2*Sxx2 - Sx2*Sx2))
r13 = np.array([sec[str(n)]["r13"] for n in ns])
rr = (r13 - 1)*np.sqrt(ns)
own_an = np.array([sec[str(n)]["own"][2] for n in ns])
own_c1 = np.array([sec[str(n)]["own"][0] for n in ns])
cr13 = np.array([sec[str(n)]["cr"][1] for n in ns])
Dm = np.array([0.3110,0.3656,0.4376,0.5082,0.5697,0.6204,0.6607,0.6920,0.7160,0.7342,0.7479,0.7582])
Dmeas = exc*np.sqrt(ns); res = Dmeas - Dm
diagshare = (1.0/col("EX1"))/e1
sig_diff1 = (mC1_42-mC1_39)/math.sqrt(sC1_42**2+sC1_39**2)
sig_diffCan = (mCan_42-mCan)/math.sqrt(sCan_42**2+sCan**2)
scatter = math.sqrt(c2C1/dC1)
print("checks: C1 %.4f+-%.4f chi2=%.1f/%d scatter=%.2f | Cpf %.4f+-%.4f chi2=%.1f/%d | Can %.4f+-%.4f chi2=%.1f/%d" % (
    mC1, sC1, c2C1, dC1, scatter, mCpf, sCpf, c2Cpf, dCpf, mCan, sCan, c2Can, dCan))
print("n>=42: C1 %.4f+-%.4f (%.1f sig) Can %.4f+-%.4f (%.1f sig) Cpf %.4f+-%.4f" % (
    mC1_42, sC1_42, sig_diff1, mCan_42, sCan_42, sig_diffCan, mCpf_42, sCpf_42))
print("trend C1 %.4f%+.5f n chi2=%.1f/%d slope %.1f sig ; exponent p=%.3f+-%.3f" % (atr, btr, c2tr, dC1, abs(btr)/sbtr, pp, spp))
print("r mean %.4f sd %.4f ; res D:", " ".join("%+.3f" % v for v in res))
print("diagshare", " ".join("%.3f" % v for v in diagshare[:3]), "->", "%.4f" % diagshare[-1], "%.4f" % diagshare[-2])
print("own_an/exc", "/".join("%.3f" % v for v in own_an/exc))
print("1/EX1 %.4f -> %.2e (%.4f)" % (1/col("EX1")[0], 1/col("EX1")[-1], 1/col("EX1")[-1]))
np.save("logs/_tmpgen.npy", np.array([mC1, sC1, mCpf, sCpf, mCan, sCan, pp, spp, rr.mean(), rr.std(ddof=1)]))
