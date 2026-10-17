# -*- coding: utf-8 -*-
"""
R1471 -- anatomy of the no-direct-cross cells + two-step Tm test.

For cells with X'=sep, Y=gab, eta=-1 and NO direct a-block--b-block edge in
mg (the R1470 remainder), record:
  - type census (X',X,Y,Y'),
  - j-endpoint roles,
  - whether a TWO-STEP Tm (transfer two usage-1 G-edges e1,e2 into f,
    in some order) yields a legal cell with eta >= +1.

Usage: python research/r1471_nocross.py [n] [maxH]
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
    typec = Counter()
    rolec = Counter()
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
                x0, y0 = edges[jj]

                def rl(xx):
                    return {g: "g", a: "a", b: "b", e[0]: "u",
                            e[1]: "v"}.get(xx, "o")
                rxy = (rl(x0), rl(y0))
                for mu, cls in A.items():
                    m10d = {(p, q): v for (p, q, v) in cls.get((1, 0), [])}
                    m01d = {(p, q): v for (p, q, v) in cls.get((0, 1), [])}
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    c00 = [(p, q) for (p, q, v) in cls.get((0, 0), [])]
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

                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        if not ((mf2, mg) in m10d and (mf, mg2) in m01d
                                and (mf2, mg2) in m11d):
                            continue
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        if Xp == "ux" or X == "ux":
                            continue
                        if eta_of((mf, mg)) != -1:
                            continue
                        if (Xp, Y) != ("sep", "gab"):
                            continue
                        # direct cross check (as R1470)
                        par = list(range(n))

                        def find(z):
                            while par[z] != z:
                                par[z] = par[par[z]]
                                z = par[z]
                            return z
                        for i2, (xx, yy) in enumerate(edges):
                            if mf >> i2 & 1:
                                r1, r2 = find(xx), find(yy)
                                if r1 != r2:
                                    par[r1] = r2
                        cu, cv = find(e[0]), find(e[1])
                        ca, cb = find(a), find(b)

                        def blk(c):
                            return "M" if c in (cu, cv) else c
                        ba, bb = blk(ca), blk(cb)
                        direct = False
                        for i2 in range(mlen):
                            if (mg >> i2) & 1:
                                xx, yy = edges[i2]
                                if {blk(find(xx)),
                                        blk(find(yy))} == {ba, bb}:
                                    direct = True
                                    break
                        if direct:
                            continue
                        stat["nocross_cells"] += 1
                        typec[(Xp, X, Y, Yp)] += 1
                        rolec[rxy] += 1
                        # two-step Tm test
                        g1edges = [i2 for i2 in range(mlen)
                                   if (mg >> i2) & 1 and not (mf >> i2) & 1
                                   and i2 != jj]
                        ok2 = False
                        for i1 in g1edges:
                            mf1, mg1 = mf | (1 << i1), mg & ~(1 << i1)
                            if not forest_ok(mf1) or (mf1, mg1) not in cellset:
                                continue
                            for i2e in g1edges:
                                if i2e == i1:
                                    continue
                                mf2b, mg2b = (mf1 | (1 << i2e),
                                              mg1 & ~(1 << i2e))
                                if not forest_ok(mf2b) \
                                        or (mf2b, mg2b) not in cellset:
                                    continue
                                if eta_of((mf2b, mg2b)) >= 1:
                                    ok2 = True
                                    break
                            if ok2:
                                break
                        stat["twostep_ok" if ok2 else "twostep_fail"] += 1
    print("== R1471 no-cross anatomy (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   -- type census --")
    for kk, c in typec.most_common(20):
        print("     %-30s %d" % (str(kk), c))
    print("   -- roles --", dict(rolec))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
