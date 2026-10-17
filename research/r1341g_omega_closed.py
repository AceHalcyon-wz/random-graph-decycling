# -*- coding: utf-8 -*-
"""
R1341-G -- conjectured CLOSED FORM for the R1341-E remainder.

    Omega := II*(I+II+III+IV) + III*IV - I*V
           ?=  Zc(H - x) * Z(H - x)

where H = N-g, {a,b,x} marked (x = the unique extra neighbour of g), and
Zc(K) = sum over forests of K with a~b of w(F).

If true, R1341-E is PROVED (RHS is a product of two forest GFs -> coefficientwise
non-negative), and hence (with R1341 (f)) Level-3 is closed for |M| = 1:
    D_g = Z(H) Zc(H) + 2 d Z(H) II + d^2 Zc(H-x) Z(H-x).

Usage: python research/r1341g_omega_closed.py exh 6 7
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import (forests, comps, monom, padd, psub,
                                      pmulpoly)
from r1341e_zeta_ineq import zeta, paddpoly


def ZK(K_n, K_edges, a, b):
    """return (Z, Zc) polynomials for graph K with marked a,b (labels kept)."""
    m = len(K_edges)
    Z = {}
    Zc = {}
    for mask in forests(K_n, K_edges):
        find = comps(K_n, K_edges, mask)
        e = monom(m, mask)
        padd(Z, e)
        if find(a) == find(b):
            padd(Zc, e)
    return Z, Zc


def omega(H_n, H_edges, a, b, x):
    I, II, III, IV, V = zeta(H_n, H_edges, a, b, x)
    S = paddpoly(paddpoly(I, II), paddpoly(III, IV))
    return psub(paddpoly(pmulpoly(II, S), pmulpoly(III, IV)), pmulpoly(I, V))


def mode_exh(nmax=6, mmax=7, seed=13):
    rnd = random.Random(seed)
    tot = bad = 0
    worst = None
    for n in range(3, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for m in range(1, min(mmax, len(allp)) + 1):
            for eset in itertools.combinations(allp, m):
                if m >= 6 and rnd.random() > 0.35:
                    continue
                for a, b, x in itertools.permutations(range(n), 3):
                    if a > b:
                        continue
                    tot += 1
                    Om = omega(n, list(eset), a, b, x)
                    # K = H - x : relabel
                    idx = {v: i for i, v in enumerate(v for v in range(n) if v != x)}
                    Ke = [(idx[u], idx[v]) for (u, v) in eset if u != x and v != x]
                    Z, Zc = ZK(n - 1, Ke, idx[a], idx[b])
                    pred = pmulpoly(Zc, Z)
                    # compare in the ORIGINAL coordinate system:
                    # build pred with zeros on x-incident edges
                    keep = [i for i, e in enumerate(eset) if x not in e]
                    mm = len(eset)
                    pred2 = {}
                    for e, c in pred.items():
                        ev = [0] * mm
                        for j, k in enumerate(keep):
                            ev[k] = e[j]
                        padd(pred2, tuple(ev), c)
                    if Om != pred2:
                        bad += 1
                        if worst is None:
                            worst = (n, list(eset), (a, b, x))
    print(f"Omega == Zc(H-x)Z(H-x): {tot} configs (n<= {nmax}, m<= {mmax}), {bad} mismatches")
    if worst:
        print("   first mismatch:", worst)
    return tot, bad


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 6,
             int(sys.argv[3]) if len(sys.argv) > 3 else 7)
