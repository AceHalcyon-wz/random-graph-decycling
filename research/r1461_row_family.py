# -*- coding: utf-8 -*-
"""
R1461 -- row-family domination search over the 11 f-transition rows.

Per context, ledger value of row r: s_r = (supply_r - demand_r) where supply
= sum c0, demand = #(X'=sep in row) + #(Y=sep in row).  Global: sum of all
rows = L1 >= 0.

Search: which minimal families F of rows satisfy sum_{r in F} s_r >= 0 in
EVERY context, covering all "negative-prone" rows?

Candidate: the negative-prone rows are
  NEGR = {sep>sep, sep>ab, sep>ga, sep>gb, gab>gab, ga>gab, gb>gab}
and the positive candidates:
  POSC = {ab>ab, ab>gab, ga>ga, gb>gb}
Enumerate subsets P of POSC; test if union(NEGR, P) is per-context >= 0.
Also test each single-row and all pairs for reporting.

Usage: python research/r1461_row_family.py [n] [maxH]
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
                        roww[(Xp, X)] += c0 - (Xp == "sep")
                        roww[(Xp, X)] -= (Y == "sep")
                    if roww:
                        ctxrows.append(roww)
    rows11 = [("sep", "sep"), ("sep", "ab"), ("sep", "ga"), ("sep", "gb"),
              ("ga", "ga"), ("ga", "gab"), ("gb", "gb"), ("gb", "gab"),
              ("ab", "ab"), ("ab", "gab"), ("gab", "gab")]
    print("== R1461 row-family domination (n=%d, maxH=%d; %d ctx) =="
          % (n, maxH, len(ctxrows)))
    # single rows
    for r in rows11:
        viol = sum(1 for cr in ctxrows if cr.get(r, 0) < 0)
        tot = sum(cr.get(r, 0) for cr in ctxrows)
        print("   single %-12s viol=%6d  total=%8d" % (str(r), viol, tot))
    # pairs
    print("   -- pairs with viol=0 --")
    for r1, r2 in itertools.combinations(rows11, 2):
        viol = sum(1 for cr in ctxrows if cr.get(r1, 0) + cr.get(r2, 0) < 0)
        if viol == 0:
            print("     PAIR OK: %s + %s" % (r1, r2))
    # NEGR + subsets of POSC
    NEGR = [("sep", "sep"), ("sep", "ab"), ("sep", "ga"), ("sep", "gb"),
            ("ga", "gab"), ("gb", "gab"), ("gab", "gab")]
    POSC = [("ab", "ab"), ("ab", "gab"), ("ga", "ga"), ("gb", "gb")]
    print("   -- NEGR + subset(POSC) tests --")
    for kk in range(0, len(POSC) + 1):
        for sub in itertools.combinations(POSC, kk):
            fam = NEGR + list(sub)
            viol = 0
            for cr in ctxrows:
                if sum(cr.get(r, 0) for r in fam) < 0:
                    viol += 1
                    if viol > 3:
                        break
            if viol == 0:
                print("     OK: NEGR + %s" % (sub,))
    # all rows
    viol = sum(1 for cr in ctxrows
               if sum(cr.get(r, 0) for r in rows11) < 0)
    print("   all-11-rows viol =", viol)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
