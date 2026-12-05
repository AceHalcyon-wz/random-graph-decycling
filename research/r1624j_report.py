# -*- coding: utf-8 -*-
# r1624j_report.py : numbers for R1624 text (constants, diagonal share, r, D table)
import json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8")
res = json.load(open("logs/r1624h_pool.json", encoding="utf-8"))
res = [r for r in res if r["n"] <= 45]
n = np.array([r["n"] for r in res], float)
for r in res:
    r["C1"] = r["e1"] * math.sqrt(r["n"]); r["C1_se"] = r["se1"] * math.sqrt(r["n"])
    r["Can"] = r["ea"] * math.sqrt(r["n"]); r["Can_se"] = r["ea_se"] * math.sqrt(r["n"])
    r["Cpf"] = r["ep"] * math.sqrt(r["n"]); r["Cpf_se"] = r["ep_se"] * math.sqrt(r["n"])
    r["D"] = r["exc"] * math.sqrt(r["n"]); r["D_se"] = r["se"] * math.sqrt(r["n"])
    r["diag"] = 1.0 / r["EX1"]; r["nondiag"] = 1.0 - r["diag"] / r["e1"]
    r["own_an"] = r["f_an"] ** 2 * r["ea"]
    r["share_an"] = r["own_an"] / r["exc"]
print("%3s %8s %8s %8s %8s %8s %8s %8s %8s" % ("n", "C1", "se", "Can", "se", "Cpf", "se", "D", "D_se"))
for r in res:
    print("%3d %8.4f %8.4f %8.3f %8.3f %8.4f %8.4f %8.4f %8.4f" % (r["n"], r["C1"], r["C1_se"], r["Can"], r["Can_se"], r["Cpf"], r["Cpf_se"], r["D"], r["D_se"]))
print()
print("%3s %10s %10s %8s %8s %8s %8s" % ("n", "1/EX1", "diag_share", "f_c1", "f_an", "own_an", "ownan/exc"))
for r in res:
    print("%3d %10.5f %10.4f %8.4f %8.4f %8.4f %8.3f" % (r["n"], r["diag"], r["diag"] / r["e1"], 1 - r["f_an"], r["f_an"], r["own_an"], r["share_an"]))
def wm(v, s):
    v = np.array(v); s = np.array(s); w = 1/s**2; m = (w*v).sum()/w.sum()
    return m, math.sqrt(1/w.sum()), float((w*(v-m)**2).sum()), len(v)-1
for lab, key, lof in (("C1", "C1", 12), ("Can", "Can", 21), ("Cpf", "Cpf", 12)):
    sub = [r for r in res if r["n"] >= lof]
    m, s, c2, dof = wm([r[key] for r in sub], [r[key+"_se"] for r in sub])
    print(lab, "n>=%d" % lof, "%.4f +- %.4f  chi2=%.1f/%d  scatter=%.2fx" % (m, s, c2, dof, math.sqrt(c2/dof)))
print()
# sector-zero intercept check: C_1 at n<=27 vs R1621
sub = [r for r in res if r["n"] <= 27]
m, s, c2, dof = wm([r["C1"] for r in sub], [r["C1_se"] for r in sub])
print("C1 n<=27: %.4f +- %.4f chi2=%.1f/%d" % (m, s, c2, dof))
