# -*- coding: utf-8 -*-
"""
R1455 -- rule extraction for negative cells (c00-level moves).

For every double-extendable non-ux c00-cell with eta = -1, enumerate all
legal ONE-STEP moves in the (c00, mu) context:
  S1 / S2 : transfer star s1 / s2 to the other side
  Tp / Tm : transfer a usage-1 H-edge (not j) f->G / G->f
  SG      : sigma swap (mf,mg) -> (mg,mf)
and check targets with eta >= +1 (unused).  Report per negative TYPE
(14 transition types) which single moves reach a positive cell, and the
distribution of the best target types.  Also test depth-2 via one
intermediate step for the types that depth-1 fails.

Usage: python research/r1455_rule_extract.py [n] [maxH]
"""
import sys
import itertools
from collections import Counter, deque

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
    byt = {}
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mk = m.build_case1(n, H, g, a, b, y1, y2, e)
            mlen = len(edges)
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
                    if not c00:
                        continue
                    cellset = set(c00)

                    def forest_ok(mask):
                        par = list(range(n))

                        def find(z):
                            while par[z] != z:
                                par[z] = par[par[z]]
                                z = par[z]
                            return z
                        for i2, (xx, yy) in enumerate(edges):
                            if mask >> i2 & 1:
                                r1, r2 = find(xx), find(yy)
                                if r1 == r2:
                                    return False
                                par[r1] = r2
                        return True

                    def eta_of(c):
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        v10 = m10d.get((mf2, mg), 0) if ef else 0
                        v01 = m01d.get((mf, mg2), 0) if eg else 0
                        v11 = m11d.get((mf2, mg2), 0) if efg else 0
                        return v10 + v01 - v11

                    def nbrs(c):
                        mf, mg = c
                        out = []
                        # star moves
                        for si in (mlen - 2, mlen - 1):
                            if (mf >> si) & 1:
                                nf, ng = mf & ~(1 << si), mg | (1 << si)
                            else:
                                nf, ng = mf | (1 << si), mg & ~(1 << si)
                            if forest_ok(nf) and forest_ok(ng):
                                out.append(((nf, ng), "S%d" % (si - mlen + 3)))
                        # sigma
                        out.append(((mg, mf), "SG"))
                        # usage-1 H edge transfers
                        for i2 in range(k):
                            if i2 == jj:
                                continue
                            inf, ing = (mf >> i2) & 1, (mg >> i2) & 1
                            if inf and not ing:
                                nf, ng = mf & ~(1 << i2), mg | (1 << i2)
                                if forest_ok(nf) and forest_ok(ng):
                                    out.append(((nf, ng), "Tp"))
                            elif ing and not inf:
                                nf, ng = mf | (1 << i2), mg & ~(1 << i2)
                                if forest_ok(nf) and forest_ok(ng):
                                    out.append(((nf, ng), "Tm"))
                        return [(t, mv) for t, mv in out if t in cellset]

                    for c in c00:
                        eta = eta_of(c)
                        if eta != -1:
                            continue
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        key = (X == "ux" or Xp == "ux", Xp, X, Y, Yp)
                        rec = byt.setdefault(key, Counter())
                        # depth 1
                        best = None
                        for t, mv in nbrs(c):
                            et = eta_of(t)
                            if et >= 1 and best is None:
                                best = ("d1", mv, et)
                        if best is not None:
                            rec["ok_d1"] += 1
                            rec["d1_move_" + best[1]] += 1
                            stat["ok_d1"] += 1
                            continue
                        # depth 2
                        found = None
                        for t1, mv1 in nbrs(c):
                            for t2, mv2 in nbrs(t1):
                                if eta_of(t2) >= 1:
                                    found = (mv1, mv2)
                                    break
                            if found:
                                break
                        if found:
                            rec["ok_d2"] += 1
                            rec["d2_pair_%s+%s" % found] += 1
                            stat["ok_d2"] += 1
                        else:
                            rec["fail"] += 1
                            stat["fail"] += 1
    print("== R1455 rule extraction (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   -- per negative type --")
    for key, rec in sorted(byt.items(), key=lambda x: -sum(x[1].values())):
        print("   TYPE %-40s n=%d  %s" % (str(key), sum(rec.values()),
                                          dict(rec)))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
