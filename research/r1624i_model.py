# -*- coding: utf-8 -*-
# r1624i_model.py : transient model  excess(n)*sqrt(n) = A*(1-exp(a-b*n))^2 + cross ; fits + peak
import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
res = json.load(open("logs/r1624h_pool.json", encoding="utf-8"))
n = np.array([r["n"] for r in res], float)
exc = np.array([r["exc"] for r in res]); se = np.array([r["se"] for r in res])
D = exc * np.sqrt(n); sD = se * np.sqrt(n)
f1 = np.array([1.0 - r["f_an"] for r in res])   # 1-f_anom
# independent fit of 1-f_an = exp(a-b n) (from pool table)
A_ = np.vstack([np.ones_like(n), n]).T; w = 1.0 / (0.02 * f1) ** 2
coef = np.linalg.solve((A_ * w[:, None]).T @ A_, (A_ * w[:, None]).T @ np.log(f1))
a_f, b_f = coef
print("fit 1-f_an : a=%.4f b=%.5f" % (a_f, b_f))
pred_u = np.exp(a_f - b_f * n)
# model with a,b fixed, fit A
X = pred_u ** 2
A_fit = float((X * D / sD ** 2).sum() / (X ** 2 / sD ** 2).sum())
chi2 = float((((D - A_fit * X) / sD) ** 2).sum())
print("A (=C_an) with a,b fixed = %.4f +- %.4f   chi2=%.1f/%d" % (A_fit, math.sqrt(1.0/(X**2/sD**2).sum()), chi2, len(n)-1))
print()
print("%3s %10s %10s %10s %8s" % ("n", "D=exc*rn", "pred", "resid", "res/sd"))
for i in range(len(n)):
    print("%3.0f %10.4f %10.4f %+10.4f %+8.2f" % (n[i], D[i], A_fit*X[i], D[i]-A_fit*X[i], (D[i]-A_fit*X[i])/sD[i]))
# refined: free 3-param fit  D = A*(1-exp(a-b n))^2  (grid over b, a from linear?)
def chi2_3(p):
    A, a, b = p
    m = A * (1.0 - np.exp(a - b * n)) ** 2
    return float((((D - m) / sD) ** 2).sum())
best = None
for b in np.arange(0.06, 0.16, 0.002):
    for a in np.arange(0.5, 1.6, 0.02):
        for A in np.arange(0.6, 1.1, 0.01):
            c = chi2_3((A, a, b))
            if best is None or c < best[0]: best = (c, A, a, b)
print()
print("3-param grid fit: A=%.3f a=%.3f b=%.4f  chi2=%.1f/%d" % (best[1], best[2], best[3], best[0], len(n)-3))
A3 = best[1]; a3 = best[2]; b3 = best[3]
uu = np.exp(a3 - b3 * n)
print("pred excess (3p):", " ".join("%.4f" % (A3 * (1 - u) ** 2 / math.sqrt(nn)) for u, nn in zip(uu, n)))
print("meas excess      :", " ".join("%.4f" % v for v in exc))
# peak of model excess(n)
ns = np.linspace(12, 60, 4801); us = np.exp(a3 - b3 * ns); ms = A3 * (1 - us) ** 2 / np.sqrt(ns)
j = int(np.argmax(ms)); print("model peak: n*=%.1f excess*=%.4f   excess*(60)=%.4f  A/2/n? " % (ns[j], ms[j], ms[-1]))
# free exponent of C1 and constant-law chi2 for exc_c1
c1 = np.array([r["e1"] for r in res]); s1 = np.array([r["se1"] for r in res])
g = np.log(c1 * np.sqrt(n)); x = np.log(n); ww = 1.0 / (0.02 ** 2)
A2 = np.vstack([np.ones_like(x), x]).T
cf = np.linalg.solve((A2 * ww).T @ A2, (A2 * ww).T @ g)
print()
print("C1 free exponent p = %.3f  (C1 = %.3f n^p)" % (cf[1], math.exp(cf[0])))
const = float((c1 / s1 ** 2).sum() / (1.0 / s1 ** 2).sum())
print("exc_c1 constant-law value %.5f, chi2=%.1f/%d ; sqrt-law chi2=%.1f/%d" %
      (const, float((((c1 - const) / s1) ** 2).sum()), len(n) - 1,
       float((((c1 * np.sqrt(n) - 0.3204) / (s1 * np.sqrt(n))) ** 2).sum()), len(n) - 1))
# anom self-share
sh = np.array([r["f_an"] ** 2 * r["ea"] / r["exc"] for r in res])
print("anom self-share:", " ".join("%.3f" % v for v in sh))
json.dump(dict(A=A_fit, a=a_f, b=b_f, A3=A3, a3=a3, b3=b3, peak_n=float(ns[j]), peak_exc=float(ms[j])),
          open("logs/r1624i_model.json", "w"), indent=1)
