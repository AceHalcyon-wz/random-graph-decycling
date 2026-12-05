# -*- coding: utf-8 -*-
# r1624l_model2.py : sector closed-form transient model for the ambient (raw) excess
import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
res = [r for r in json.load(open("logs/r1624h_pool.json", encoding="utf-8")) if r["n"] <= 45]
n = np.array([r["n"] for r in res], float)
D = np.array([r["exc"] * math.sqrt(r["n"]) for r in res]); sD = np.array([r["se"] * math.sqrt(r["n"]) for r in res])
u = np.array([1.0 - r["f_an"] for r in res])          # f_c1 + f_pfm  (small)
fc1 = np.array([1.0 - r["f_an"] for r in res])
def wls(x, y, s):
    x = np.array(x, float); y = np.array(y, float); s = np.array(s, float); w = 1/s**2
    X = np.vstack([np.ones_like(x), x]).T
    A = (X*w[:,None]).T @ X; b = (X*w[:,None]).T @ y; cov = np.linalg.inv(A); p = cov @ b
    r = y - X@p
    return p[0], p[1], math.sqrt(cov[0,0]), math.sqrt(cov[1,1]), float((w*r**2).sum()), len(x)-2
# fit 1-f_an = exp(a-b n) on n>=15 (n=12 anom sector tiny)
m = n >= 15
a_f, b_f, sa, sb, c2, dof = wls(n[m], np.log(u[m]), np.full(m.sum(), 0.06))
print("ln(1-f_an) = %.4f - %.5f n   (chi2=%.1f/%d, se_slope=%.5f)" % (a_f, -b_f, c2, dof, sb))
# fit f_c1 = exp(c-d n)
c_c, d_c, sc, sd_, c2b, dofb = wls(n[m], np.log(fc1[m]), np.full(m.sum(), 0.04))
print("ln f_c1    = %.4f - %.4f n   (chi2=%.1f/%d, se_slope=%.4f)" % (c_c, -d_c, c2b, dofb, sd_))
# constants from sector fits (n>=21 for anom, all for c1)
def wm(v, s):
    v = np.array(v); s = np.array(s); w = 1/s**2; mm = (w*v).sum()/w.sum()
    return mm, math.sqrt(1/w.sum())
C1, C1s = wm([r["e1"]*math.sqrt(r["n"]) for r in res], [r["se1"]*math.sqrt(r["n"]) for r in res])
san = [r for r in res if r["n"] >= 21]
Can, Cans = wm([r["ea"]*math.sqrt(r["n"]) for r in san], [r["ea_se"]*math.sqrt(r["n"]) for r in san])
print("C1=%.4f+-%.4f  Can=%.4f+-%.4f" % (C1, C1s, Can, Cans))
R13 = [1.059, 1.065, 1.070, 1.073, 1.064, 1.065, 1.063, 1.067, 1.063, 1.055, 1.071, 1.057]
rv = [(r["n"], (R13[i]-1)*math.sqrt(r["n"])) for i, r in enumerate(res) if R13[i] is not None]
rbar = float(np.mean([v for _, v in rv])); rsd = float(np.std([v for _, v in rv], ddof=1))
print("r = (R13-1)*sqrt(n) : mean %.4f sd %.4f  (n=%d pts)" % (rbar, rsd, len(rv)))
print("  values:", " ".join("%.2f" % v for _, v in rv))
# model
def model(nn):
    uu = np.exp(a_f + b_f*nn); ff = np.exp(c_c + d_c*nn) - 0.03
    return Can*(1-uu)**2 + C1*ff**2 + 2*ff*(1-uu)*rbar
print()
print("%3s %8s %8s %8s %8s" % ("n", "D_meas", "D_model", "resid", "res/sd"))
chi = 0.0
for i in range(len(n)):
    pred = model(n[i]); chi += ((D[i]-pred)/sD[i])**2
    print("%3.0f %8.4f %8.4f %+8.4f %+8.2f" % (n[i], D[i], pred, D[i]-pred, (D[i]-pred)/sD[i]))
print("chi2(total)=%.1f/%d" % (chi, len(n)))
print()
for nn in (45, 48, 54, 60, 72, 84, 120):
    print("predict n=%3d : excess=%.4f  D=%.4f  f_c1=%.4f  f_an=%.4f" % (nn, model(nn)/math.sqrt(nn), model(nn), math.exp(c_c+d_c*nn), 1-math.exp(a_f+b_f*nn)))
ns = np.linspace(12, 120, 10801); ex = model(ns)/np.sqrt(ns); j = int(np.argmax(ex))
print("model peak: n*=%.1f excess*=%.4f  ; n=39 pred %.4f ; n=45 pred %.4f" % (ns[j], ex[j], model(39)/math.sqrt(39), model(45)/math.sqrt(45)))
