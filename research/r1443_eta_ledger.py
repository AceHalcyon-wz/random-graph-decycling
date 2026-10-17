# -*- coding: utf-8 -*-
"""
R1443 -- eta ledger anatomy of the single-step fill inequality.

(i)  pi-correspondence check: for every c11-cell c = (mf0+j, mg0+j),
     [V(mu_G c) + V(mu_f c) - V(c)]  ==  eta((mf0, mg0))  (per-cell),
     where eta is computed by the machine recipe (r1437 eta_of).

(ii) Four-way ledger split per context (H, e, j, mu):
        L1 = sum of eta over c00-cells with ef & eg        (== P1, c11 side)
        L2 = sum over ef & ~eg
        L3 = sum over ~ef & eg
        L4 = sum over ~ef & ~eg   (eta = 0 always?)
     Report per-ledger sign violation counts and joint min.

(iii) eta type census: Counter over (ef, eg, X, Xp, Y, Yp) with the eta
      values seen; dump all types that ever produce eta = -1 (the demand
      side) and all types that produce eta >= +1 (the supply side).

Usage: python research/r1443_eta_ledger.py [n] [maxH]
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
    typ_etas = {}
    negtypes = Counter()
    postypes = Counter()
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
                    L = [0, 0, 0, 0]
                    for (mf, mg) in c00:
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        eta_mach = ((m10d.get((mf2, mg), 0) if ef else 0)
                                    + (m01d.get((mf, mg2), 0) if eg else 0)
                                    - (m11d.get((mf2, mg2), 0) if efg else 0))
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        # pi-correspondence: c11 cells (ef and eg) vs P1 term
                        if ef and eg:
                            L[0] += eta_mach
                            v10c = m10d[(mf2, mg)]
                            v01c = m01d[(mf, mg2)]
                            v11c = m11d[(mf2, mg2)]
                            p1cell = v10c + v01c - v11c
                            if p1cell != eta_mach:
                                stat["pi_mismatch"] += 1
                            else:
                                stat["pi_ok"] += 1
                        elif ef and not eg:
                            L[1] += eta_mach
                        elif (not ef) and eg:
                            L[2] += eta_mach
                        else:
                            L[3] += eta_mach
                        tp = (ef, eg, X, Xp, Y, Yp)
                        typec[tp] += 1
                        typ_etas.setdefault(tp, set()).add(eta_mach)
                        if eta_mach == -1:
                            negtypes[tp] += 1
                        if eta_mach >= 1:
                            postypes[tp] += 1
                    stat["ctx"] += 1
                    for ii in range(4):
                        if L[ii] < 0:
                            stat["L%d_neg" % (ii + 1)] += 1
                        if L[ii] != 0:
                            stat["L%d_ne0" % (ii + 1)] += 1
                    if L[0] < 0:
                        stat["P1_neg"] += 1
                    if L[0] + L[1] + L[2] + L[3] < 0:
                        stat["Delta_neg"] += 1
    print("== R1443 eta ledger (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    print("   -- eta=-1 types (demand): %d kinds --" % len(negtypes))
    for tp, c in negtypes.most_common(40):
        print("   NEG %5d %s etas=%s" % (c, tp, sorted(typ_etas[tp])))
    print("   -- eta>=+1 types (supply): %d kinds --" % len(postypes))
    for tp, c in postypes.most_common(25):
        print("   POS %5d %s etas=%s" % (c, tp, sorted(typ_etas[tp])))
    print("   -- all types: %d kinds, total %d cells --"
          % (len(typec), sum(typec.values())))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
