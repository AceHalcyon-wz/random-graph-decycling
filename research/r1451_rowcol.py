# -*- coding: utf-8 -*-
"""
R1451 -- row/column structure of the eta ledger on the transition grid.

Aggregate (over cells) the quantity eta by (Y,Y') column and (X',X) row.
Test candidate structural laws:
  (COL) for each G-transition (Y,Y'): sum over f-transitions of eta >= 0
        (accumulated per context, then sign check per context x column)
  (ROW) symmetric statement.
Also report global aggregates (all cells) by column and row.

Usage: python research/r1451_rowcol.py [n] [maxH]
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


def main(n=6, maxH=3):
    m = load("r1371", "research/r1371_case1_kernel.py")
    m10 = load("r1410", "research/r1410_verify_reduction.py")
    g, a, b, y1, y2 = n - 1, 0, 1, 2, 3
    npairs = list(itertools.combinations(range(n - 1), 2))
    star = [(g, y1), (g, y2)]
    stat = Counter()
    col_glob = Counter()
    row_glob = Counter()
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
                    cols = Counter()
                    rows = Counter()
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        if not (ef and eg and efg):
                            continue
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        if X == "ux" or Xp == "ux":
                            continue
                        eta = (m10d[(mf2, mg)] + m01d[(mf, mg2)]
                               - m11d[(mf2, mg2)])
                        cols[(Y, Yp)] += eta
                        rows[(Xp, X)] += eta
                        col_glob[(Y, Yp)] += eta
                        row_glob[(Xp, X)] += eta
                    for cc, vv in cols.items():
                        if vv < 0:
                            stat["col_neg"] += 1
                            stat["col_neg_%s" % (cc,)] += 1
                    for rr, vv in rows.items():
                        if vv < 0:
                            stat["row_neg"] += 1
                            stat["row_neg_%s" % (rr,)] += 1
                    stat["ctx"] += 1
    print("== R1451 row/col structure (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        if not kk.startswith("col_neg_") and not kk.startswith("row_neg_"):
            print("   ", kk, stat[kk])
    print("   -- col_neg breakdown --")
    for kk in sorted(stat):
        if kk.startswith("col_neg_"):
            print("   ", kk, stat[kk])
    print("   -- row_neg breakdown --")
    for kk in sorted(stat):
        if kk.startswith("row_neg_"):
            print("   ", kk, stat[kk])
    print("   -- global column sums --")
    for kk, v in sorted(col_glob.items(), key=lambda x: x[1]):
        print("     %-14s %8d" % (str(kk), v))
    print("   -- global row sums --")
    for kk, v in sorted(row_glob.items(), key=lambda x: x[1]):
        print("     %-14s %8d" % (str(kk), v))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
