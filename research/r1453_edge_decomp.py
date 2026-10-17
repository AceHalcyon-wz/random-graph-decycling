# -*- coding: utf-8 -*-
"""
R1453 -- edge/coupling decomposition of L1 (double-extendable ledger).

Using eta = -pX'qX' - pYqY + pX'qY + pYqX' - dpF*dqG - dqF*dpG + rX' + rY,
accumulate five ledgers per context over double-extendable non-ux cells:
  E_f = -sum pX'qX'      (f-edge term)
  E_g = -sum pYqY        (G-edge term)
  C   = +sum(pX'qY + pYqX')  (cross-coupling)
  D   = -sum(dpF*dqG + dqF*dpG)  (delta crossings)
  R   = +sum(rX' + rY)   (ab credits)
Report per-context sign stats of each and of key partial sums
(E_f+E_g, C+D+R, etc.) plus global totals.

Usage: python research/r1453_edge_decomp.py [n] [maxH]
"""
import sys
import itertools
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
import importlib.util


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P_OF = {"gab": 0, "ga": 0, "gb": 1, "ab": 1, "sep": 1}
Q_OF = {"gab": 0, "ga": 1, "gb": 0, "ab": 1, "sep": 1}
R_OF = {"gab": 0, "ga": 0, "gb": 0, "ab": 1, "sep": 0}


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    tot = Counter()
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
            k = len(H)
            for jj in range(k):
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    m10d = {(p, q): v for (p, q, v) in cls.get((1, 0), [])}
                    m01d = {(p, q): v for (p, q, v) in cls.get((0, 1), [])}
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    c00 = [(p, q) for (p, q, v) in cls.get((0, 0), [])]
                    Ef = Eg = C = D = R = 0
                    ncell = 0
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        if not ((mf2, mg) in m10d and (mf, mg2) in m01d
                                and (mf2, mg2) in m11d):
                            continue
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        if X == "ux" or Xp == "ux":
                            continue
                        pXp, qXp = P_OF[Xp], Q_OF[Xp]
                        pX, qX = P_OF[X], Q_OF[X]
                        pY, qY = P_OF[Y], Q_OF[Y]
                        pYp, qYp = P_OF[Yp], Q_OF[Yp]
                        dpF, dqF = pXp - pX, qXp - qX
                        dpG, dqG = pY - pYp, qY - qYp
                        Ef += -pXp * qXp
                        Eg += -pY * qY
                        C += pXp * qY + pY * qXp
                        D += -(dpF * dqG + dqF * dpG)
                        R += R_OF[Xp] + R_OF[Y]
                        ncell += 1
                    if ncell == 0:
                        continue
                    L1 = Ef + Eg + C + D + R
                    stat["ctx"] += 1
                    for nm, v in (("Ef", Ef), ("Eg", Eg), ("C", C),
                                  ("D", D), ("R", R), ("L1", L1),
                                  ("Ef+Eg", Ef + Eg), ("C+D+R", C + D + R),
                                  ("Ef+Eg+C", Ef + Eg + C)):
                        tot[nm] += v
                        if v < 0:
                            stat[nm + "_neg"] += 1
                        if v != 0:
                            stat[nm + "_ne0"] += 1
    print("== R1453 edge/coupling decomposition (n=%d, maxH=%d) =="
          % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   -- global totals --")
    for kk, v in sorted(tot.items()):
        print("     %-10s %d" % (kk, v))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
