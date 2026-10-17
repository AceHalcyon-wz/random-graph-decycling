# -*- coding: utf-8 -*-
"""
R1425 -- signature analysis of the eta = -1 cells (single-step fill inequality).

For every (config, j, mu) context (as in R1418), and every c00-cell c=(f,G):
  V10 = value of (f+j, G)   [if f+j forest]
  V01 = value of (f, G+j)   [if G+j forest]
  V11 = value of (f+j, G+j) [if both]
  eta(c) = 1_ef V10 + 1_eg V01 - 1_efg V11
We record the FULL type signature:
  q00 = (phi(f), gamma(G)), q10 = (phi(f+j), gamma(G)),
  q01 = (phi(f), gamma(G+j)), q11 = (phi(f+j), gamma(G+j))
plus flags (ef, eg, efg) and eta.  Aggregate counts by signature for
eta=-1 (negatives) and eta>0 (positives), and print the distributions.

Purpose: locate a signature-level map that could underlie the explicit
injection {eta=-1} -> {eta=+1, +2} (R1423 next target).

Usage: python research/r1425_eta_signatures.py [n] [maxH]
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
    sigN = Counter()
    sigP = Counter()
    aggN = Counter()
    aggP = Counter()
    stat = Counter()
    for maskH in range(1 << len(npairs)):
        if bin(maskH).count("1") > maxH:
            continue
        H = [npairs[i] for i in range(len(npairs)) if maskH >> i & 1]
        Nedges = set(H) | set(star)
        cands = [p for p in itertools.combinations(range(n), 2)
                 if p not in Nedges]
        for e in cands:
            entries, edges, mm2 = m.build_case1(n, H, g, a, b, y1, y2, e)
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
                    c00 = cls.get((0, 0), [])
                    if not c00:
                        continue
                    m10d = {(mf, mg): v for (mf, mg, v) in cls.get((1, 0), [])}
                    m01d = {(mf, mg): v for (mf, mg, v) in cls.get((0, 1), [])}
                    m11d = {(mf, mg): v for (mf, mg, v) in cls.get((1, 1), [])}

                    def typ(pair, ext):
                        """type signature of cell; ext=(0,0,0,0) fine."""
                        mf, mg = pair
                        ft = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        gt = m10.type_g(edges, mg, n, g, a, b)
                        return (ft, gt)

                    need = 0
                    for (mf, mg, v) in c00:
                        mf2 = mf | (1 << jj)
                        mg2 = mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        V10 = m10d.get((mf2, mg), 0) if ef else 0
                        V01 = m01d.get((mf, mg2), 0) if eg else 0
                        V11 = m11d.get((mf2, mg2), 0) if efg else 0
                        eta = V10 + V01 - V11
                        q00 = typ((mf, mg), None)
                        q10 = typ((mf2, mg), None) if ef else None
                        q01 = typ((mf, mg2), None) if eg else None
                        q11 = typ((mf2, mg2), None) if efg else None
                        sig = (q10, q01, q11)
                        if eta == -1:
                            sigN[sig] += 1
                            aggN[(tuple(map(str, q00)),)] += 1
                            need += 1
                        elif eta >= 1:
                            sigP[sig] += eta
                            aggP[(tuple(map(str, q00)),)] += eta
                    stat["contexts"] += 1
                    if need:
                        stat["neg_contexts"] += 1
                        stat["neg_total"] += need
    print("== R1425 eta signatures (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("== negative signatures (q10,q01,q11) -> count ==")
    for s, c in sigN.most_common(30):
        print("   N", c, s)
    print("== positive signatures -> capacity ==")
    for s, c in sigP.most_common(30):
        print("   P", c, s)
    print("== negatives by q00 ==")
    for s, c in aggN.most_common(15):
        print("   Nq00", c, s)
    print("== positives by q00 ==")
    for s, c in aggP.most_common(15):
        print("   Pq00", c, s)


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
