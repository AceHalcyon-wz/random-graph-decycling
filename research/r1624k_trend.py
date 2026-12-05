# -*- coding: utf-8 -*-
import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
res = [r for r in json.load(open("logs/r1624h_pool.json", encoding="utf-8")) if r["n"] <= 45]
n = np.array([r["n"] for r in res], float)
def wls(x, y, s):
    x = np.array(x, float); y = np.array(y, float); s = np.array(s, float); w = 1/s**2
    X = np.vstack([np.ones_like(x), x]).T
    A = (X*w[:,None]).T @ X; b = (X*w[:,None]).T @ y
    cov = np.linalg.inv(A); p = cov @ b
    r = y - X@p; chi2 = float((w*r**2).sum())
    return p[0], p[1], math.sqrt(cov[0,0]), math.sqrt(cov[1,1]), chi2, len(x)-2
for key, se, lab in (("e1","se1","exc_c1"), ("ea","ea_se","exc_an"), ("ep","ep_se","exc_pf"), ("exc","se","exc_raw")):
    y = np.array([r[key] for r in res]); s = np.array([r[se] for r in res])
    # (a) linear in n for y*sqrt(n) = C (trend in C)
    a,b,sa,sb,c2,dof = wls(n, y*np.sqrt(n), s*np.sqrt(n))
    print("%-8s C(n)= (%8.4f +- %.4f) + (%+.5f +- %.5f) n   chi2=%.1f/%d" % (lab, a, sa, b, sb, c2, dof))
    # (b) free power law: log y = logC + p log n
    w = (s/y)**2  # var of log y
    a2,b2,sa2,sb2,c22,dof2 = wls(np.log(n), np.log(y), np.sqrt(w))
    print("         log-log: C=%.4f  p=%.3f +- %.3f  chi2=%.1f/%d" % (math.exp(a2), b2, sb2, c22, dof2))
