# -*- coding: utf-8 -*-
"""
R1463 -- exhaustive subset enumeration over the 5 X'-groups (and the
Y-groups), reporting the violation counts of every nonempty subset.

X'-groups: G_sep, G_ga, G_gb, G_ab, G_gab (as in R1462).
Y-groups : H_sep, H_ga, H_gb, H_ab, H_gab by column class of Y.

Usage: python research/r1463_subsets.py [n] [maxH]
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
    ctxrows = []
    ctxcols = []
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
                    roww = Counter()
                    colw = Counter()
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
                        roww[(Xp, X)] += led
                        colw[(Y, Yp)] += led
                    if roww:
                        ctxrows.append(roww)
                        ctxcols.append(colw)
    GX = {
        "G_sep": [("sep", "sep"), ("sep", "ab"), ("sep", "ga"), ("sep", "gb")],
        "G_ga": [("ga", "ga"), ("ga", "gab")],
        "G_gb": [("gb", "gb"), ("gb", "gab")],
        "G_ab": [("ab", "ab"), ("ab", "gab")],
        "G_gab": [("gab", "gab")],
    }
    GY = {
        "H_sep": [("sep", "sep"), ("sep", "ab"), ("sep", "ga"), ("sep", "gb")],
        "H_ga": [("ga", "ga"), ("ga", "gab")],
        "H_gb": [("gb", "gb"), ("gb", "gab")],
        "H_ab": [("ab", "ab"), ("ab", "gab")],
        "H_gab": [("gab", "gab")],
    }

    def viol_of(name, G, ctxs):
        keys = sorted(G.keys())
        print("   -- %s subsets --" % name)
        for kk in range(1, len(keys) + 1):
            for sub in itertools.combinations(keys, kk):
                fam = []
                for s in sub:
                    fam += G[s]
                v = 0
                for cr in ctxs:
                    if sum(cr.get(r, 0) for r in fam) < 0:
                        v += 1
                        if v > 20000:
                            break
                if v == 0:
                    print("     ZERO-VIOL subset: %s" % (sub,))

    viol_of("X'-group", GX, ctxrows)
    viol_of("Y-group", GY, ctxcols)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
