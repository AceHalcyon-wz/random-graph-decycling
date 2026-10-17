# -*- coding: utf-8 -*-
"""
R1449 -- delta-form of eta (candidate exact identity).

Nondegenerate (ef & eg, no ux on the f side):
  eta = W(X,Y) + W(X',Y') - W(X,Y')
with X=tf(mf+j), X'=tf(mf), Y=tg(mg), Y'=tg(mg+j).  Substituting
pX = pX' - dpF, qX = qX' - dqF, pY' = pY - dpG, qY' = qY - dqG gives

  eta = -(pX'-pY)(qX'-qY)
        - dpF*dqG - dqF*dpG
        + rY + rX'

where dpF = pX'-pX>=0, dqF = qX'-qX>=0, dpG = pY-pY'>=0, dqG = qY-qY'>=0.

(Gauge form: eta = dpG*(qX-qY) + dqG*(pX-pY) + dpG*dqG
                 - (pX'-pY')(qX'-qY') + rY + rX'.)

This script verifies BOTH algebraically-identical forms against the machine
eta, cell by cell, over the double-extendable, non-ux cells.

Usage: python research/r1449_delta_form.py [n] [maxH]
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
    bad = []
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
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        if not (ef and eg and efg):
                            continue
                        eta_mach = (m10d[(mf2, mg)] + m01d[(mf, mg2)]
                                    - m11d[(mf2, mg2)])
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        if X == "ux" or Xp == "ux":
                            stat["skip_ux"] += 1
                            continue
                        pX, qX = P_OF[X], Q_OF[X]
                        pXp, qXp = P_OF[Xp], Q_OF[Xp]
                        pY, qY = P_OF[Y], Q_OF[Y]
                        pYp, qYp = P_OF[Yp], Q_OF[Yp]
                        dpF, dqF = pXp - pX, qXp - qX
                        dpG, dqG = pY - pYp, qY - qYp
                        assert dpF >= 0 and dqF >= 0 and dpG >= 0 and dqG >= 0
                        fA = (-(pXp - pY) * (qXp - qY)
                              - dpF * dqG - dqF * dpG
                              + R_OF[Y] + R_OF[Xp])
                        fB = (dpG * (qX - qY) + dqG * (pX - pY)
                              + dpG * dqG
                              - (pXp - pYp) * (qXp - qYp)
                              + R_OF[Y] + R_OF[Xp])
                        if fA != eta_mach:
                            stat["dA_mismatch"] += 1
                            if len(bad) < 6:
                                bad.append(("A", X, Xp, Y, Yp, eta_mach,
                                            fA, fB))
                        else:
                            stat["dA_ok"] += 1
                        if fB != eta_mach:
                            stat["dB_mismatch"] += 1
                        else:
                            stat["dB_ok"] += 1
    print("== R1449 delta-form (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    for r in bad:
        print("   BAD", r)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
