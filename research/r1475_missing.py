# -*- coding: utf-8 -*-
"""
R1475 -- anatomy of canonical_missing cells (X'=sep, Y=gab, eta=-1).

Buckets:
  B1: has legal direct cross edge with image eta >= 1   (r1472-mapped)
  B2: no B1, but TWO-STEP Tm yields eta >= 1            (r1471-style)
  B3: neither.
For B2/B3: record type census, compressed f-block sequence of a shortest
a--b path in mg (BFS), and for B3 whether ANY one-step move among
{S1,S2,SG,Tp} gives eta>=1.

Usage: python research/r1475_missing.py [n] [maxH]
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
    seqc = Counter()
    typ3 = Counter()
    d1c3 = Counter()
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

                    def nbr_names(c):
                        mf, mg = c
                        out = []
                        for si in (mlen - 2, mlen - 1):
                            if (mf >> si) & 1:
                                nf, ng = mf & ~(1 << si), mg | (1 << si)
                            else:
                                nf, ng = mf | (1 << si), mg & ~(1 << si)
                            if forest_ok(nf) and forest_ok(ng) \
                                    and (nf, ng) in cellset:
                                out.append(((nf, ng), "S%d" % (si - mlen + 3)))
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
                        # f-side block function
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
                        # B1: direct cross with positive image
                        b1 = False
                        for i2 in range(mlen):
                            if not ((mg >> i2) & 1):
                                continue
                            xx, yy = edges[i2]
                            if {blk(find(xx)), blk(find(yy))} != {ba, bb}:
                                continue
                            nf, ng = mf | (1 << i2), mg & ~(1 << i2)
                            if (nf, ng) in cellset and eta_of((nf, ng)) >= 1:
                                b1 = True
                                break
                        if b1:
                            stat["B1"] += 1
                            continue
                        # B2: two-step Tm
                        g1edges = [i2 for i2 in range(mlen)
                                   if (mg >> i2) & 1 and not (mf >> i2) & 1]
                        b2 = False
                        for i1 in g1edges:
                            nf1, ng1 = mf | (1 << i1), mg & ~(1 << i1)
                            if not forest_ok(nf1) or (nf1, ng1) not in cellset:
                                continue
                            for i2e in g1edges:
                                if i2e == i1:
                                    continue
                                nf2, ng2 = nf1 | (1 << i2e), ng1 & ~(1 << i2e)
                                if not forest_ok(nf2) or \
                                        (nf2, ng2) not in cellset:
                                    continue
                                if eta_of((nf2, ng2)) >= 1:
                                    b2 = True
                                    break
                            if b2:
                                break
                        if b2:
                            stat["B2"] += 1
                            continue
                        stat["B3"] += 1
                        typ3[(Xp, m10.type_f(edges, mf2, n, e[0], e[1],
                                             g, a, b),
                              Y, m10.type_g(edges, mg2, n, g, a, b))] += 1
                        # block sequence of a--b path in mg (BFS)
                        adj = {}
                        for i2 in range(mlen):
                            if (mg >> i2) & 1:
                                xx, yy = edges[i2]
                                adj.setdefault(xx, []).append(yy)
                                adj.setdefault(yy, []).append(xx)
                        prev = {a: None}
                        dq = deque([a])
                        while dq:
                            cur = dq.popleft()
                            if cur == b:
                                break
                            for nb in adj.get(cur, []):
                                if nb not in prev:
                                    prev[nb] = cur
                                    dq.append(nb)
                        path = []
                        cur = b
                        while cur is not None:
                            path.append(cur)
                            cur = prev.get(cur)
                        path.reverse()
                        lab = []
                        for v in path:
                            lb = blk(find(v))
                            tag = "a" if lb == ba else ("b" if lb == bb
                                                       else ("g" if lb ==
                                                             blk(find(g))
                                                             else ("M" if lb
                                                                   == "M"
                                                                   else "o")))
                            if not lab or lab[-1] != tag:
                                lab.append(tag)
                        seqc["".join(lab)] += 1
                        # any non-Tm one-step?
                        d1 = Counter()
                        for nxt, mv in nbr_names((mf, mg)):
                            if eta_of(nxt) >= 1 and not mv.startswith("T"):
                                d1[mv] += 1
                        d1c3[str(sorted(d1)) if d1 else "none"] += 1
    print("== R1475 missing-cell anatomy (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   -- B3 types --")
    for kk, c in typ3.most_common(15):
        print("     %-40s %d" % (str(kk), c))
    print("   -- B3 block sequences (a__b path) --")
    for kk, c in seqc.most_common(15):
        print("     %-20s %d" % (kk, c))
    print("   -- B3 non-T one-step moves --", dict(d1c3))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
