# -*- coding: utf-8 -*-
"""
R1477 -- full Tm-channel injection test (B1 single-step + B2 two-step).

For (sep,.)x(gab,.) negative cells:
  B1: canonical single Tm  (min-index legal direct cross edge with eta>=1)
  B2: canonical two-step Tm (lex-min (i1,i2) pair of usage-1 G-edges whose
      sequential transfer keeps cells in c00 and ends with eta>=1)
  B3: none (recorded).
Check collisions within each bucket and across buckets, per context.

Usage: python research/r1477_tm_injection.py [n] [maxH]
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

                    owners = {}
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
                        # B1
                        tgt = None
                        tag = None
                        for i2 in range(mlen):
                            if not ((mg >> i2) & 1):
                                continue
                            xx, yy = edges[i2]
                            if {blk(find(xx)), blk(find(yy))} == {ba, bb}:
                                nf, ng = mf | (1 << i2), mg & ~(1 << i2)
                                if (nf, ng) in cellset and \
                                        eta_of((nf, ng)) >= 1:
                                    tgt = (nf, ng)
                                    tag = "B1"
                                    break
                        if tgt is None:
                            g1 = [i2 for i2 in range(mlen)
                                  if (mg >> i2) & 1 and not (mf >> i2) & 1]
                            found = None
                            for i1 in g1:
                                nf1, ng1 = mf | (1 << i1), mg & ~(1 << i1)
                                if not forest_ok(nf1) or \
                                        (nf1, ng1) not in cellset:
                                    continue
                                for i2e in g1:
                                    if i2e == i1:
                                        continue
                                    nf2, ng2 = (nf1 | (1 << i2e),
                                                ng1 & ~(1 << i2e))
                                    if not forest_ok(nf2) or \
                                            (nf2, ng2) not in cellset:
                                        continue
                                    if eta_of((nf2, ng2)) >= 1:
                                        found = (nf2, ng2)
                                        break
                                if found:
                                    break
                            if found:
                                tgt = found
                                tag = "B2"
                        if tgt is None:
                            stat["B3"] += 1
                            continue
                        stat[tag] += 1
                        if tgt in owners:
                            stat["collision_%s_x_%s" % (owners[tgt], tag)]\
                                += 1
                        else:
                            owners[tgt] = tag
    print("== R1477 Tm-channel injection (n=%d, maxH=%d) =="
          % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
