# -*- coding: utf-8 -*-
import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
res = [r for r in json.load(open("logs/r1624h_pool.json", encoding="utf-8")) if r["n"] <= 45]
n = np.array([r["n"] for r in res], float)
def wm(sub, key):
    v = np.array([r[key] for r in sub]); s = np.array([r[key+"_se"] for r in sub]); w = 1/s**2
    m = (w*v).sum()/w.sum(); return m, math.sqrt(1/w.sum()), float((w*(v-m)**2).sum()), len(v)-1
for key, lab in (("e1","exc_c1"), ("ep","exc_pf"), ("ea","exc_an"), ("exc","exc_raw")):
    for r in res:
        r[key+"_se"] = r["se1"] if key=="e1" else (r["ep_se"] if key=="ep" else (r["ea_se"] if key=="ea" else r["se"]))
for lo, hi, tag in ((12,39,"n<=39"), (42,45,"n>=42"), (12,27,"n<=27")):
    sub = [r for r in res if lo <= r["n"] <= hi]
    for key, lab, sc in (("e1","C1","sqrt"), ("ea","Can","sqrt"), ("ep","Cpf","sqrt")):
        if key == "ea" and lo < 18: continue
        vals = [(r[key]*math.sqrt(r["n"]), r[key+"_se"]*math.sqrt(r["n"])) for r in sub]
        v = np.array([a for a,b in vals]); s = np.array([b for a,b in vals]); w = 1/s**2
        m = (w*v).sum()/w.sum(); se = math.sqrt(1/w.sum()); chi2 = float((w*(v-m)**2).sum())
        print("%-8s %-4s %s : %.4f +- %.4f  chi2=%.1f/%d scatter=%.2fx" % (tag, lab, sc, m, se, chi2, len(v)-1, math.sqrt(chi2/max(1,len(v)-1))))
print()
# raw-excess apparent exponent over two windows
def fitp(sub):
    x = np.log([r["n"] for r in sub]); y = np.log([r["exc"] for r in sub]); s = np.array([r["se"]/r["exc"] for r in sub])
    X = np.vstack([np.ones_like(x), x]).T; w = 1/s**2
    cov = np.linalg.inv((X*w[:,None]).T @ X); p = cov @ ((X*w[:,None]).T @ y)
    return math.exp(p[0]), p[1], math.sqrt(cov[1,1])
for hi in (27, 30, 39, 45):
    sub = [r for r in res if r["n"] <= hi]
    C, p, sp = fitp(sub)
    print("raw excess ~ n^p  over n<=%2d (%2d pts): p=%.3f +- %.3f  (C=%.4f)" % (hi, len(sub), p, sp, C))
print()
# C1 free exponent and linear trend, 12 pts
c1 = np.array([r["e1"]*math.sqrt(r["n"]) for r in res]); s1 = np.array([r["se1"]*math.sqrt(r["n"]) for r in res])
w = 1/s1**2
X = np.vstack([np.ones_like(n), n]).T
cov = np.linalg.inv((X*w[:,None]).T @ X); p = cov @ ((X*w[:,None]).T @ c1)
print("C1 = (%.4f +- %.4f) + (%+.5f +- %.5f) n ; chi2=%.1f/%d" % (p[0], math.sqrt(cov[0,0]), p[1], math.sqrt(cov[1,1]), float((w*(c1-X@p)**2).sum()), len(n)-2))
X2 = np.vstack([np.ones_like(n), np.log(n)]).T
w2 = 1/(s1/c1)**2
cov2 = np.linalg.inv((X2*w2[:,None]).T @ X2); p2 = cov2 @ ((X2*w2[:,None]).T @ np.log(c1))
print("C1 ~ n^p : p = %.3f +- %.3f" % (p2[1], math.sqrt(cov2[1,1])))
print("C1(n<=39)=%.4f  C1(n>=42)=%.4f   (diff %.1f sigma)" % (
    float((c1[:10]/s1[:10]**2).sum()/(1/s1[:10]**2).sum()), float((c1[10:]/s1[10:]**2).sum()/(1/s1[10:]**2).sum()),
    abs(float((c1[:10]/s1[:10]**2).sum()/(1/s1[:10]**2).sum()) - float((c1[10:]/s1[10:]**2).sum()/(1/s1[10:]**2).sum()))/math.sqrt(1/(1/s1[:10]**2).sum()+1/(1/s1[10:]**2).sum())))
print("C1 se at 42/45:", "%.4f %.4f" % (s1[10], s1[11]))
