# -*- coding: utf-8 -*-
"""
R1462 -- X'-group self-sufficiency tests.

Groups of rows by X':
  G_sep = 4 rows (X'=sep), G_ga = 2, G_gb = 2, G_ab = 2, G_gab = 1.
Test per-context nonnegativity of group sums, and of G_gab supplemented by
subsets of {G_sep, G_ga, G_gb, G_ab}.  Also NEGR-free variants.

Usage: python research/r1462_groups.py [n] [maxH]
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
    ctxsums = []   # per-context: dict row -> ledger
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
                        roww[(Xp, X)] += c0 - (Xp == "sep") - (Y == "sep")
                    if roww:
                        ctxsums.append(roww)
    G = {
        "G_sep": [("sep", "sep"), ("sep", "ab"), ("sep", "ga"), ("sep", "gb")],
        "G_ga": [("ga", "ga"), ("ga", "gab")],
        "G_gb": [("gb", "gb"), ("gb", "gab")],
        "G_ab": [("ab", "ab"), ("ab", "gab")],
        "G_gab": [("gab", "gab")],
    }
    print("== R1462 X'-group tests (n=%d, maxH=%d; %d ctx) =="
          % (n, maxH, len(ctxsums)))

    def test(fam, cap=100000):
        viol = 0
        for cr in ctxsums:
            if sum(cr.get(r, 0) for r in fam) < 0:
                viol += 1
                if viol > cap:
                    break
        return viol

    for gn, rows in G.items():
        print("   %-6s viol=%5d  total=%8d"
              % (gn, test(rows), sum(sum(cr.get(r, 0) for r in rows)
                                     for cr in ctxsums)))
    print("   -- G_gab supplemented by subsets of the other groups --")
    others = ["G_sep", "G_ga", "G_gb", "G_ab"]
    for kk in range(0, 5):
        for sub in itertools.combinations(others, kk):
            fam = list(G["G_gab"])
            for s in sub:
                fam += G[s]
            viol = test(fam)
            if viol == 0:
                print("     OK: G_gab + %s" % (sub,))
    print("   -- pairwise group unions --")
    allG = ["G_sep", "G_ga", "G_gb", "G_ab", "G_gab"]
    for g1, g2 in itertools.combinations(allG, 2):
        v = test(G[g1] + G[g2])
        if v == 0:
            print("     OK: %s + %s" % (g1, g2))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
