# -*- coding: utf-8 -*-
"""
R1470 -- cross-block edge lemma machine check (Tm-existence).

For negative cells of the B-family (X'=X=gab, Y=sep), verify:
 (1) in G (=mg), any edge connecting the f-side a-block to the b-block
     must be usage-1 (i.e. cannot lie in mf) -- otherwise mf would
     connect a and b, contradicting sep;
 (2) such a cross edge EXISTS (direct a-block--b-block edge in mg);
     if not, record the alternative two-step structure.

The f-side blocks are computed on mf with the u,v-merge semantics
(rep: u,v land in the same marked block 'M').

Usage: python research/r1470_crossblock.py [n] [maxH]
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

                    def comps(mask):
                        par = list(range(n))

                        def find(z):
                            while par[z] != z:
                                par[z] = par[par[z]]
                                z = par[z]
                            return z
                        for i2, (xx, yy) in enumerate(edges):
                            if mask >> i2 & 1:
                                r1, r2 = find(xx), find(yy)
                                if r1 != r2:
                                    par[r1] = r2
                        return find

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
                        eta = (m10d[(mf2, mg)] + m01d[(mf, mg2)]
                               - m11d[(mf2, mg2)])
                        if eta != -1:
                            continue
                        if (Xp, Y) != ("sep", "gab"):
                            continue
                        stat["cells"] += 1
                        # f-side blocks with u,v merge semantics
                        findf = comps(mf)
                        cu, cv = findf(e[0]), findf(e[1])
                        ca, cb2 = findf(a), findf(b)
                        cg = findf(g)

                        def blk(c):
                            if c in (cu, cv):
                                return "M"
                            return c
                        blk_a, blk_b, blk_g = blk(ca), blk(cb2), blk(cg)
                        if blk_a == blk_b:
                            stat["f_a_eq_b_unexpected"] += 1
                            continue
                        # hunt direct cross edges in mg
                        cros = []
                        for i2 in range(mlen):
                            if (mg >> i2) & 1:
                                xx, yy = edges[i2]
                                bx, by = blk(findf(xx)), blk(findf(yy))
                                if {bx, by} == {blk_a, blk_b}:
                                    cros.append(i2)
                        if not cros:
                            stat["no_direct_cross"] += 1
                        else:
                            stat["has_direct_cross"] += 1
                            for i2 in cros:
                                inf = (mf >> i2) & 1
                                ing = (mg >> i2) & 1
                                if inf and ing:
                                    stat["cross_usage2"] += 1
                                elif ing and not inf:
                                    stat["cross_usage1"] += 1
                                elif inf and not ing:
                                    stat["cross_usage_f1"] += 1
    print("== R1470 cross-block lemma (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
