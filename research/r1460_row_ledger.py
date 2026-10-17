# -*- coding: utf-8 -*-
"""
R1460 -- row/column decomposition of the reduced target
  Sigma c0 >= #{X'=sep} + #{Y=sep}
where c0 = c - rX' - rY = pX'qY + pYqX' - dpF*dqG - dqF*dpG.

Row ledger: for each f-transition (X',X): sum c0 vs demand (rowSX + rowSY)
  rowSX = #(X'=sep) in row, rowSY = #(Y=sep) in row.
Col ledger: symmetric.  Report per-(context,row) and per-(context,col)
violations, plus global sums.

Usage: python research/r1460_row_ledger.py [n] [maxH]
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
    stat = Counter()
    rowglob = Counter()
    colglob = Counter()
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
                    rows = Counter()
                    cols = Counter()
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
                        rows[(Xp, X)] += c0
                        rows[(Xp, X) + ("dX",)] += (Xp == "sep")
                        rows[(Xp, X) + ("dY",)] += (Y == "sep")
                        cols[(Y, Yp)] += c0
                        cols[(Y, Yp) + ("dX",)] += (Xp == "sep")
                        cols[(Y, Yp) + ("dY",)] += (Y == "sep")
                    for rk in {(k2[0], k2[1]) for k2 in rows}:
                        v = rows[rk]
                        d = rows[rk + ("dX",)] + rows[rk + ("dY",)]
                        if v < d:
                            stat["row_viol"] += 1
                            stat["row_viol_%s" % (rk,)] += 1
                        rowglob[rk] += v
                        rowglob[rk + ("D",)] += d
                    for ck in {(k2[0], k2[1]) for k2 in cols}:
                        v = cols[ck]
                        d = cols[ck + ("dX",)] + cols[ck + ("dY",)]
                        if v < d:
                            stat["col_viol"] += 1
                            stat["col_viol_%s" % (ck,)] += 1
                        colglob[ck] += v
                        colglob[ck + ("D",)] += d
    print("== R1460 row/col ledger of Sigma c0 >= demands (n=%d, maxH=%d)"
          % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   -- global row ledger (supply vs demand) --")
    for rk, v in sorted(rowglob.items()):
        if not (isinstance(rk, tuple) and "D" in rk):
            print("     %-14s supply=%8d demand=%8d" % (str(rk), v,
                  rowglob[rk + ("D",)]))
    print("   -- global col ledger --")
    for ck, v in sorted(colglob.items()):
        if not (isinstance(ck, tuple) and "D" in ck):
            print("     %-14s supply=%8d demand=%8d" % (str(ck), v,
                  colglob[ck + ("D",)]))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
