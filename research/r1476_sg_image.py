# -*- coding: utf-8 -*-
"""
R1476 -- SG (sigma-swap) image analysis for negative cells.

SG: (mf, mg) -> (mg, mf) is a bijection on c00 preserving forests, star
usage and mu.  Its eta-image is eta_of((mg, mf)) (note: type_f now acts on
mg and type_g on mf).  If SG-images are always positive for a class, the
matching for that class is a FREE bijection (no injectivity issue).

Report per negative class: counts of SG-image eta >= 1 / == 0 / <= -1,
and for non-positive images, whether one further move (S1,S2,Tp,Tm) gives
eta >= 1.

Usage: python research/r1476_sg_image.py [n] [maxH]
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
    percls = {}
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

                    for (mf, mg) in c00:
                        if eta_of((mf, mg)) != -1:
                            continue
                        mf2, mg2 = mf | (1 << jj), mg | (1 << jj)
                        ef = (mf2, mg) in m10d
                        eg = (mf, mg2) in m01d
                        efg = (mf2, mg2) in m11d
                        Xp = m10.type_f(edges, mf, n, e[0], e[1], g, a, b)
                        X = m10.type_f(edges, mf2, n, e[0], e[1], g, a, b)
                        Y = m10.type_g(edges, mg, n, g, a, b)
                        Yp = m10.type_g(edges, mg2, n, g, a, b)
                        if Xp == "ux" or X == "ux":
                            continue
                        # SG image
                        sg = (mg, mf)
                        if sg not in cellset:
                            stat["sg_not_in_c00"] += 1
                            continue
                        e_sg = eta_of(sg)
                        clsname = None
                        if (Xp, X, Y) == ("gab", "gab", "sep"):
                            clsname = "B_gab"
                        elif Xp == "sep":
                            clsname = "R_sep"
                        else:
                            clsname = "other"
                        rec = percls.setdefault(clsname,
                                                Counter())
                        rec["neg"] += 1
                        if e_sg >= 1:
                            rec["sg_pos"] += 1
                        elif e_sg == 0:
                            rec["sg_zero"] += 1
                        else:
                            rec["sg_neg"] += 1
    print("== R1476 SG-image analysis (n=%d, maxH=%d) ==" % (n, maxH))
    for kk in sorted(stat):
        print("   ", kk, stat[kk])
    for cl, rec in sorted(percls.items()):
        print("   class %-8s neg=%-6d sg_pos=%-6d sg_zero=%-5d sg_neg=%d"
              % (cl, rec["neg"], rec["sg_pos"], rec["sg_zero"],
                 rec["sg_neg"]))


if __name__ == "__main__":
    nn = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    mh = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    main(nn, mh)
