# -*- coding: utf-8 -*-
"""
R1437 -- anatomy of the star-sigma residuals (negative cells with NO positive
in the 8-element group orbit <sigma, s1, s2>).

For every negative cell: compute its full star-sigma orbit {sigma^a s1^b s2^c}
(valid members only), check whether any member has eta >= +1.  If none:
record (q10,q01,q11) signature, eta of each valid orbit member, and the
positions of u,v,x,y relative to the f/G partitions at the cell level.

Usage: python research/r1437_star_sigma_residual.py [n] [maxH]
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
    sigc = Counter()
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
            for jj in range(k):
                A = {}
                for (nuH, mf, mg, V) in entries:
                    aj = (mf >> jj) & 1
                    bj = (mg >> jj) & 1
                    mu = tuple(nuH[i] for i in range(k) if i != jj)
                    A.setdefault(mu, {}).setdefault((aj, bj), []).append(
                        (mf, mg, V))
                for mu, cls in A.items():
                    c00 = [(p, q) for (p, q, v) in cls.get((0, 0), [])]
                    if not c00:
                        continue
                    m10d = {(p, q): v for (p, q, v) in cls.get((1, 0), [])}
                    m01d = {(p, q): v for (p, q, v) in cls.get((0, 1), [])}
                    m11d = {(p, q): v for (p, q, v) in cls.get((1, 1), [])}
                    cellset = set(c00)

                    def eta_of(c):
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        V10 = m10d.get((mf2, mg), 0) if ef else 0
                        V01 = m01d.get((mf, mg2), 0) if eg else 0
                        V11 = m11d.get((mf2, mg2), 0) if efg else 0
                        return V10 + V01 - V11

                    def sig_of(c):
                        mf, mg = c
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        q10 = (m10.type_f(edges, mf2, n, e[0], e[1], g, a, b),
                               m10.type_g(edges, mg, n, g, a, b)) \
                            if ef else None
                        q01 = (m10.type_f(edges, mf, n, e[0], e[1], g, a, b),
                               m10.type_g(edges, mg2, n, g, a, b)) \
                            if eg else None
                        q11 = (m10.type_f(edges, mf2, n, e[0], e[1], g, a, b),
                               m10.type_g(edges, mg2, n, g, a, b)) \
                            if efg else None
                        return (q10, q01, q11)

                    def star_moves(mf, mg):
                        out = []
                        for si in (mk - 2, mk - 1):
                            if (mf >> si) & 1:
                                mf2 = mf & ~(1 << si)
                                mg2 = mg | (1 << si)
                            else:
                                mf2 = mf | (1 << si)
                                mg2 = mg & ~(1 << si)
                            if forest_ok(mf2) and forest_ok(mg2):
                                out.append((mf2, mg2))
                        return out

                    def orbit(c):
                        """all cells reachable by sigma, s1, s2 (group orbit)."""
                        seen = {c}
                        frontier = [c]
                        while frontier:
                            cur = frontier.pop()
                            nxt = [(cur[1], cur[0])] + star_moves(*cur)
                            for t in nxt:
                                if t in cellset and t not in seen:
                                    seen.add(t)
                                    frontier.append(t)
                        return seen

                    for c in c00:
                        if eta_of(c) != -1:
                            continue
                        orb = orbit(c)
                        if any(eta_of(t) >= 1 for t in orb):
                            stat["resolved_by_starsigma"] += 1
                        else:
                            stat["residual"] += 1
                            sigc[tuple(map(str, sig_of(c)))] += 1
                            etas = tuple(sorted(eta_of(t) for t in orb))
                            stat["resid_etas_%s" % (etas,)] += 1
    print("== R1437 star-sigma residuals (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   residual signatures:")
    for s, c in sigc.most_common(15):
        print("   R", c, s)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
