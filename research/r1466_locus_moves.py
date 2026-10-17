# -*- coding: utf-8 -*-
"""
R1466 -- tightened negative locus (X'=sep or Y=sep) + move-image type census.

(a) Tightened locus check:  eta < 0  ==>  X' == 'sep' or Y == 'sep'.
(b) For each negative type, for each single move (S1,S2,SG,Tp,Tm), record
    the image type (ef,eg,X,Xp,Y,Yp) distribution and eta of the image to
    determine whether the image type is determined by the move alone.

Usage: python research/r1466_locus_moves.py [n] [maxH]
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
    movimages = {}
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
                        return (m10d.get((mf2, mg), 0)
                                + m01d.get((mf, mg2), 0)
                                - m11d.get((mf2, mg2), 0))

                    def nbrs(c):
                        mf, mg = c
                        out = []
                        for si in (mlen - 2, mlen - 1):
                            if (mf >> si) & 1:
                                nf, ng = mf & ~(1 << si), mg | (1 << si)
                            else:
                                nf, ng = mf | (1 << si), mg & ~(1 << si)
                            if forest_ok(nf) and forest_ok(ng):
                                out.append(((nf, ng), "S%d" % (si - mlen + 3)))
                        out.append(((mg, mf), "SG"))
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

                    def types_of(c):
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        return (ef, eg, efg, Xp, X, Y, Yp)

                    for c in c00:
                        eta = eta_of(c)
                        if eta >= 0:
                            continue
                        t_, t2_, efgl, Xp, X, Y, Yp = types_of(c)
                        stat["neg"] += 1
                        if not (Xp == "sep" or Y == "sep"):
                            stat["TIGHT_LOCUS_VIOL"] += 1
                        key = (Xp, X, Y, Yp)
                        for nxt, mv in nbrs(c):
                            ntag = types_of(nxt)
                            (movimages.setdefault(key, Counter())
                             [mv + "|" + str(ntag[3:])]) += 1
    print("== R1466 tight locus + move images (n=%d, maxH=%d) =="
          % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   -- move-image type distributions per negative type --")
    for key in sorted(movimages):
        c = movimages[key]
        print("   TYPE %s (moves: %d)" % (str(key), sum(c.values())))
        for kk, v in c.most_common(8):
            print("      %-46s %d" % (kk, v))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
