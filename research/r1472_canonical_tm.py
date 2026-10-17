# -*- coding: utf-8 -*-
"""
R1472 -- canonical Tm map and its injectivity check.

For (sep,.)x(gab,.) negative cells with a direct cross edge, define the
canonical Tm move: transfer the SMALLEST-INDEX direct cross edge e from G
to f.  Record the target cell (mf+e, mg-e) and:
  - whether target eta >= 1,
  - collisions: two different negative cells in the same context mapping
    to the SAME target.
Report collision rate and target-eta stats.

Usage: python research/r1472_canonical_tm.py [n] [maxH]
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
                    cellset = set(c00)

                    def eta_of(c):
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        return (m10d.get((mf2, mg), 0)
                                + m01d.get((mf, mg2), 0)
                                - m11d.get((mf2, mg2), 0))

                    targets = Counter()
                    nneg = 0
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        if not ((mf2, mg) in m10d and (mf, mg2) in m01d
                                and (mf2, mg2) in m11d):
                            continue
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        if Xp != "sep" or Y != "gab":
                            continue
                        if eta_of((mf, mg)) != -1:
                            continue
                        nneg += 1
                        # f-side blocks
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

                        def blk(c):
                            return "M" if c in (cu, cv) else c
                        if blk(find(a)) == blk(find(b)):
                            continue
                        tgt = None
                        for i2 in range(mlen):
                            if not ((mg >> i2) & 1):
                                continue
                            xx, yy = edges[i2]
                            if {blk(find(xx)), blk(find(yy))} == \
                                    {blk(find(a)), blk(find(b))}:
                                nf, ng = mf | (1 << i2), mg & ~(1 << i2)
                                if (nf, ng) in cellset and \
                                        eta_of((nf, ng)) >= 1:
                                    tgt = (nf, ng)
                                    break
                        if tgt is None:
                            stat["canonical_missing"] += 1
                            continue
                        stat["mapped"] += 1
                        et = eta_of(tgt)
                        stat["tgt_eta_pos" if et >= 1 else "tgt_eta_le0"] += 1
                        targets[tgt] += 1
                    if nneg:
                        stat["ctx_with_neg"] += 1
                        col = sum(c - 1 for c in targets.values() if c > 1)
                        stat["collisions"] += col
                        if col:
                            stat["ctx_with_collision"] += 1
    print("== R1472 canonical Tm map (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
