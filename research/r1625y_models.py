# -*- coding: utf-8 -*-
# r1625y_models.py : D(n)=exc*sqrt(n) anatomy + two competing asymptotic readings
import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
main = json.load(open("logs/r1625z_main.json", encoding="utf-8"))
print("%3s %9s %9s %9s %9s %9s %9s" % ("n", "D=exc*sn", "own_an*sn", "cross13*sn", "C1 f1^2", "Can", "rest"))
rows = []
for r in main:
    n = r["n"]; sn = math.sqrt(n)
    D = r["exc"] * sn
    own_an = r["own_an"] * sn
    cr13 = r["cross13"] * sn
    c1term = r["C1"] * r["f_c1"] ** 2
    rest = D - own_an - cr13 - c1term
    rows.append((n, D, own_an, cr13, c1term, r["Can"], rest))
    print("%3d %9.4f %9.4f %9.4f %9.4f %9.4f %+9.4f" % (n, D, own_an, cr13, c1term, r["Can"], rest))
print()
print("=== hypothesis A: Can = const = 0.8073 -> D_pred(n) = own_an_pred + rest, own_an_pred = Can f_an^2 ===")
for n, D, own_an, cr13, c1term, Can, rest in rows:
    r0 = [x for x in main if x["n"] == n][0]
    pred = 0.8073 * r0["f_an"] ** 2 + cr13 + c1term + rest
    print("n=%2d  D_meas=%.4f  D_predA=%.4f  diff=%+.4f  (%+.1f%%)" % (n, D, pred, D - pred, 100 * (D - pred) / pred))
print()
print("=== slope of D vs sqrt(n) (if excess saturates at e_inf then D ~ e_inf*sqrt(n)) ===")
nn = np.array([x[0] for x in rows], float); DD = np.array([x[1] for x in rows])
A = np.vstack([np.ones_like(nn), np.sqrt(nn)]).T
coef, *_ = np.linalg.lstsq(A, DD, rcond=None)
print("D = %.4f %+.4f sqrt(n)  (=> implied e_inf = %.4f)" % (coef[0], coef[1], coef[1]))
sel = nn >= 21
coef2, *_ = np.linalg.lstsq(np.vstack([np.ones_like(nn[sel]), np.sqrt(nn[sel])]).T, DD[sel], rcond=None)
print("n>=21: D = %.4f %+.4f sqrt(n)  (=> e_inf = %.4f)" % (coef2[0], coef2[1], coef2[1]))
print()
print("=== predictions for n=48,60,100 under two readings ===")
for n in (48, 60, 100):
    f1 = 0.7697 * math.exp(-0.1046 * (n - 12)); fan = 1 - f1
    for lab, can in (("A: Can=0.807 const", 0.807), ("B: excess saturates 0.145", 0.145 * math.sqrt(n))):
        exc = (can * fan ** 2) / math.sqrt(n)
        print("  n=%3d %-24s exc=%.4f  Can=%.3f  P[X>0]>=%.4f" % (n, lab, exc, can, 1 / (1 + exc)))
