# -*- coding: utf-8 -*-
"""
R1481 -- negative-type x channel crosstab (n6h3).

For every negative cell, classify by type and record which channel (in the
R1479 priority order) resolves it.  Output the crosstab to define the
per-type canonical rules.

Usage: python research/r1481_crosstab.py [n] [maxH]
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
    cells_t = {}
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

                    def nbr(c):
                        mf, mg = c
                        out = []
                        for si in (mlen - 2, mlen - 1):
                            if (mf >> si) & 1:
                                nf, ng = mf & ~(1 << si), mg | (1 << si)
                            else:
                                nf, ng = mf | (1 << si), mg & ~(1 << si)
                            if forest_ok(nf) and forest_ok(ng) \
                                    and (nf, ng) in cellset:
                                out.append(((nf, ng),
                                            "S%d" % (si - mlen + 3)))
                        out.append(((mg, mf), "SG"))
                        for i2 in range(k):
                            if i2 == jj:
                                continue
                            inf, ing = (mf >> i2) & 1, (mg >> i2) & 1
                            if inf and not ing:
                                nf, ng = mf & ~(1 << i2), mg | (1 << i2)
                                if forest_ok(nf) and forest_ok(ng) \
                                        and (nf, ng) in cellset:
                                    out.append(((nf, ng), "Tp"))
                            elif ing and not inf:
                                nf, ng = mf | (1 << i2), mg & ~(1 << i2)
                                if forest_ok(nf) and forest_ok(ng) \
                                        and (nf, ng) in cellset:
                                    out.append(((nf, ng), "Tm"))
                        return out

                    for (mf, mg) in c00:
                        if eta_of((mf, mg)) != -1:
                            continue
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        key = (Xp, X, Y, Yp)
                        ch = None
                        # tm1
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
                        ba, bb = blk(find(a)), blk(find(b))
                        if ba != bb:
                            for i2 in range(mlen):
                                if not ((mg >> i2) & 1):
                                    continue
                                xx, yy = edges[i2]
                                if {blk(find(xx)), blk(find(yy))} == {ba, bb}:
                                    nf, ng = (mf | (1 << i2),
                                              mg & ~(1 << i2))
                                    if (nf, ng) in cellset \
                                            and eta_of((nf, ng)) >= 1:
                                        ch = "tm1"
                                        break
                        if ch is None:
                            g1 = [i2 for i2 in range(mlen)
                                  if (mg >> i2) & 1 and not (mf >> i2) & 1]
                            found = False
                            for i1 in g1:
                                nf1, ng1 = mf | (1 << i1), mg & ~(1 << i1)
                                if not forest_ok(nf1) \
                                        or (nf1, ng1) not in cellset:
                                    continue
                                for i2e in g1:
                                    if i2e == i1:
                                        continue
                                    nf2, ng2 = (nf1 | (1 << i2e),
                                                ng1 & ~(1 << i2e))
                                    if not forest_ok(nf2) \
                                            or (nf2, ng2) not in cellset:
                                        continue
                                    if eta_of((nf2, ng2)) >= 1:
                                        found = True
                                        break
                                if found:
                                    break
                            if found:
                                ch = "tm2"
                        if ch is None:
                            sg = (mg, mf)
                            if sg in cellset and eta_of(sg) >= 1:
                                ch = "sg"
                        if ch is None:
                            for nxt, mv in nbr((mf, mg)):
                                if mv in ("S1", "S2", "Tp") \
                                        and eta_of(nxt) >= 1:
                                    ch = mv
                                    break
                        if ch is None:
                            ch = "none"
                        rec = cells_t.setdefault(key, Counter())
                        rec[ch] += 1
    print("== R1481 type x channel crosstab (n=%d, maxH=%d) =="
          % (n, maxH))
    tot = Counter()
    for key in sorted(cells_t, key=lambda k2: -sum(
            cells_t[k2].values())):
        rec = cells_t[key]
        tot.update(rec)
        print("   %-30s %s" % (str(key), dict(rec)))
    print("   TOTAL:", dict(tot))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
