# -*- coding: utf-8 -*-
"""
R1467 -- anatomy of the sep-region (rows X'=sep, cols Y=sep).

Blocks:  R = sep-rows (4), C = sep-cols (4), both relative to the 11x11
grid; ledger = c0 - [X'=sep] - [Y=sep] (== eta).

Blocks measured per context:
  B_RC = R & C (4x4 = 16 cells)
  B_R  = R \ C
  B_C  = C \ R
  B_out = complement (kernel; should be >= 0 per-cell)
Report violation counts of each block sum and of unions:
  R (=core+RC), C (=core+RC), R|C, kernel, total.

Usage: python research/r1467_sep_region.py [n] [maxH]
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


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    ctxsums = []   # per-context: dict ledger by (X',X,Y,Y')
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
                    cellw = Counter()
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
                        c0 = (pXp * qY + pY * qXp
                              - dpF * dqG - dqF * dpG)
                        led = c0 - (Xp == "sep") - (Y == "sep")
                        cellw[(Xp, X, Y, Yp)] += led
                    if cellw:
                        ctxsums.append(cellw)
    print("== R1467 sep-region anatomy (n=%d, maxH=%d; %d ctx) =="
          % (n, maxH, len(ctxsums)))

    def blocksum(cw):
        RC = R = C = out = 0
        for k, v in cw.items():
            Xs = (k[0] == "sep")
            Ys = (k[2] == "sep")
            if Xs and Ys:
                RC += v
            elif Xs:
                R += v
            elif Ys:
                C += v
            else:
                out += v
        return RC, R, C, out

    names = ["RC(4x4)", "Rsep(rows)", "Csep(cols)", "kernel"]
    viol = [0, 0, 0, 0]
    # unions
    extras = {"R|C": 0, "kernel+": 0, "total": 0, "R_only": 0, "C_only": 0}
    tots = [0, 0, 0, 0]
    for cw in ctxsums:
        RC, R, C, out = blocksum(cw)
        vals = [RC, R, C, out]
        for i in range(4):
            tots[i] += vals[i]
            if vals[i] < 0:
                viol[i] += 1
        if RC + R + C < 0:
            extras["R|C"] += 1
        if out + R + C < 0:
            extras["kernel+"] += 1
        if RC + R + C + out < 0:
            extras["total"] += 1
        if R + RC < 0:
            extras["R_only"] += 1
        if C + RC < 0:
            extras["C_only"] += 1
    for i, nm in enumerate(names):
        print("   %-10s total=%9d  viol=%5d" % (nm, tots[i], viol[i]))
    print("   unions: ", dict(extras))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
