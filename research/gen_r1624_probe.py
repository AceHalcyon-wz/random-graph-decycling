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
EX, exc, se, e1, se1 = col("EX"), col("exc"), col("se"), col("e1"), col("se1")
ep, epse, ea = col("ep"), col("ep_se"), col("ea")
fan, f1pf, G = col("f_an"), col("f1pf"), col("G")
trim, med = col("trim"), col("medbt")
C1m = e1 * np.sqrt(ns); Cpfm = ep * np.sqrt(ns); Canm = ea * np.sqrt(ns)

def wmean(v, s):
    v = np.asarray(v, float); s = np.asarray(s, float); w = 1.0 / s ** 2
    m = float((w * v).sum() / w.sum())
    return m, float(math.sqrt(1.0 / w.sum())), float((w * (v - m) ** 2).sum()), len(v) - 1

def sel(mask):
    m = np.array(mask, bool); return [x[m] for x in (C1m, e1, ep, epse, ea)]
c1_all = wmean(C1m, e1 * 0 + 1e-9)  # placeholder (replaced below)
# SE for C1: use se1*sqrt(n)
C1se = se1 * np.sqrt(ns); Cpfse = epse * np.sqrt(ns); Canse = col("ea_se") * np.sqrt(ns)
def fitln(x, y, sy):
    x = np.asarray(x, float); y = np.asarray(y, float); sy = np.asarray(sy, float); w = 1.0 / sy ** 2
    S = w.sum(); Sx = (w * x).sum(); Sy = (w * y).sum(); Sxx = (w * x * x).sum(); Sxy = (w * x * y).sum()
    b = (S * Sxy - Sx * Sy) / (S * Sxx - Sx * Sx); a = (Sy - b * Sx) / S
    chi2 = float((w * (y - (a + b * x)) ** 2).sum())
    sa = math.sqrt(Sxx / (S * Sxx - Sx * Sx)); sb = math.sqrt(S / (S * Sxx - Sx * Sx))
    return a, b, sa, sb, chi2, len(x) - 2

mC1, sC1, chiC1, dofC1 = wmean(C1m, C1se)
mCpf, sCpf, chiCpf, dofCpf = wmean(Cpfm, Cpfse)
mask21 = np.array(ns) >= 21
mCan, sCan, chiCan, dofCan = wmean(Canm[mask21], Canse[mask21])
mask39 = np.array(ns) <= 39; mask42 = np.array(ns) >= 42; mask27 = np.array(ns) <= 27
mC1_39, sC1_39, chiC1_39, dofC1_39 = wmean(C1m[mask39], C1se[mask39])
mC1_42, sC1_42, chiC1_42, dofC1_42 = wmean(C1m[mask42], C1se[mask42])
mCan_42, sCan_42, chiCan_42, dofCan_42 = wmean(Canm[mask42], Canse[mask42])
mCpf_42, sCpf_42, chiCpf_42, dofCpf_42 = wmean(Cpfm[mask42], Cpfse[mask42])
mC1_27, sC1_27, chiC1_27, dofC1_27 = wmean(C1m[mask27], C1se[mask27])
# constant law for exc_1 (exc_1 = const, weighted)
mconst1, sconst1, chiconst1, dofconst1 = wmean(e1, se1)
# trend C1 vs n
a_tr, b_tr, sa_tr, sb_tr, chi_tr, dof_tr = fitln(ns, C1m, C1se)
# ln EX, ln f1pf, ln(1-fan)
f_lnEX = fitln(ns, np.log(EX), col("se") * 0 + 1.0)
hmm = (np.log(EX))
# use relative errors: se(ln EX) approx se_exc? not available; EX error unknown -> use unweighted-ish with sy=1
f_lnEX = fitln(ns, np.log(EX), np.ones(len(ns)))
f_lnf1 = fitln(ns, np.log(f1pf), np.ones(len(ns)))
f_lnfan_all = fitln(ns, np.log(1 - fan), np.ones(len(ns)))
f_lnfan_39 = fitln(np.array(ns)[mask39], np.log(1 - fan)[mask39], np.ones(mask39.sum()))
# raw exponent
f_exp = fitln(ns, np.log(exc), se / exc)
f_exp39 = fitln(np.array(ns)[mask39], np.log(exc)[mask39], (se / exc)[mask39])
# sectors
own_an = np.array([sec[str(n)]["own"][2] for n in ns]); own_c1 = np.array([sec[str(n)]["own"][0] for n in ns])
cr13 = np.array([sec[str(n)]["cr"][1] for n in ns]); cr12 = np.array([sec[str(n)]["cr"][0] for n in ns])
cr13se = np.array([sec[str(n)]["cr_se"][1] for n in ns]); cr12se = np.array([sec[str(n)]["cr_se"][0] for n in ns])
f1 = np.array([sec[str(n)]["f"][0] for n in ns]); fan_s = np.array([sec[str(n)]["f"][2] for n in ns])
r13 = np.array([sec[str(n)]["r13"] for n in ns])
rr = (r13 - 1) * np.sqrt(ns); rr_se = cr13se / (2 * f1 * fan_s) * np.sqrt(ns)
mrr, srr, chirr, dofrr = wmean(rr, rr_se)
print("CONSTANTS")
print(" C1 all %.4f +- %.4f chi2=%.1f/%d" % (mC1, sC1, chiC1, dofC1))
print(" C1 n<=39 %.4f +- %.4f chi2=%.1f/%d" % (mC1_39, sC1_39, chiC1_39, dofC1_39))
print(" C1 n>=42 %.4f +- %.4f chi2=%.1f/%d" % (mC1_42, sC1_42, chiC1_42, dofC1_42))
print(" C1 n<=27 %.4f +- %.4f chi2=%.1f/%d" % (mC1_27, sC1_27, chiC1_27, dofC1_27))
print(" Cpf all %.4f +- %.4f chi2=%.1f/%d ; n>=42 %.4f +- %.4f" % (mCpf, sCpf, chiCpf, dofCpf, mCpf_42, sCpf_42))
print(" Can n>=21 %.4f +- %.4f chi2=%.1f/%d ; n>=42 %.4f +- %.4f" % (mCan, sCan, chiCan, dofCan, mCan_42, sCan_42))
print(" ratios %.3f %.3f %.3f" % (mC1 / mCpf, mCan / mC1, mCan / mCpf))
print(" const-law exc1 %.5f +- %.5f chi2=%.1f/%d" % (mconst1, sconst1, chiconst1, dofconst1))
print(" trend C1: a=%.4f b=%.5f chi2=%.1f/%d ; exponent p=%.3f +- %.3f" % (a_tr, b_tr, chi_tr, dof_tr, b_tr * mC1 / mC1, sb_tr / a_tr))
print(" ln EX: a=%.4f b=%.5f chi2=%.1f/%d" % (f_lnEX[0], f_lnEX[1], f_lnEX[4], f_lnEX[5]))
print(" ln f1pf: a=%.4f b=%.5f chi2=%.1f/%d" % (f_lnf1[0], f_lnf1[1], f_lnf1[4], f_lnf1[5]))
print(" ln(1-fan) all: a=%.4f b=%.5f chi2=%.1f/%d" % (f_lnfan_all[0], f_lnfan_all[1], f_lnfan_all[4], f_lnfan_all[5]))
print(" ln(1-fan) n<=39: a=%.4f b=%.5f chi2=%.1f/%d" % (f_lnfan_39[0], f_lnfan_39[1], f_lnfan_39[4], f_lnfan_39[5]))
print(" raw exp all: b=%.3f +- %.3f ; n<=39: b=%.3f +- %.3f" % (f_exp[1], f_exp[3], f_exp39[1], f_exp39[3]))
print(" r=(R13-1)sq: %.3f +- %.3f chi2=%.1f/%d" % (mrr, srr, chirr, dofrr))
print(" 1/EX1 series:", " ".join("%.4f" % (1.0 / x) for x in col("EX1")))
print(" diag share:", " ".join("%.3f" % ((1.0 / x) / y) for x, y in zip(col("EX1"), e1)))
print(" fan:", " ".join("%.4f" % v for v in fan))
print(" f1pf:", " ".join("%.3f" % v for v in f1pf))
print(" tail top5:", " ".join("%.3f" % tail[str(n)]["top5"] for n in ns))
print(" tail trim1:", " ".join("%.4f" % tail[str(n)]["trim1"] for n in ns))
np.save("logs/_r1624_gen_tmp.npy", np.array([0]))
