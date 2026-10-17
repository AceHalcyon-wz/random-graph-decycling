# -*- coding: utf-8 -*-
"""
R1450 -- transition-type table of eta (j-action anatomy).

For each double-extendable non-ux cell we record the pair of transitions
  (X' -> X)   [f side: type without j -> type with j]
  (Y  -> Y')  [G side: type without j -> type with j]
and the value eta (machine).  Goal: census of transition pairs and their
eta values; find structural laws (which pairs occur, which eta they carry).

Usage: python research/r1450_trans_table.py [n] [maxH]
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
    # first pass: transition census over all cells (any ef/eg status)
    trans_f = Counter()
    trans_g = Counter()
    pair_count = Counter()
    pair_etas = {}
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
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        if ef:
                            X = m10.type_f(edges, mf2, n, e[0], e[1],
                                           g, a, b)
                            if Xp != "ux" and X != "ux":
                                trans_f[(Xp, X)] += 1
                        if eg:
                            Yp = m10.type_g(edges, mg2, n, g, a, b)
                            trans_g[(Y, Yp)] += 1
                        if ef and eg and efg:
                            if Xp == "ux" or X == "ux":
                                continue
                            eta = (m10d[(mf2, mg)] + m01d[(mf, mg2)]
                                   - m11d[(mf2, mg2)])
                            key = (Xp, X, Y, Yp)
                            pair_count[key] += 1
                            pair_etas.setdefault(key, set()).add(eta)
    print("== R1450 transition table (n=%d, maxH=%d) ==" % (n, maxH))
    print("   -- f-side transitions (X' -> X), all ef cells, non-ux --")
    for kk, c in sorted(trans_f.items()):
        print("     %-8s -> %-4s : %d" % (kk[0], kk[1], c))
    print("   -- G-side transitions (Y -> Y'), all eg cells --")
    for kk, c in sorted(trans_g.items()):
        print("     %-8s -> %-4s : %d" % (kk[0], kk[1], c))
    print("   -- (X',X,Y,Y') pairs with eta values (top 60) --")
    for kk, c in pair_count.most_common(60):
        print("     %-34s %7d  etas=%s" % (str(kk), c,
                                           sorted(pair_etas[kk])))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
