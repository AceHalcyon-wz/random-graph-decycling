# -*- coding: utf-8 -*-
"""
R1372 -- renormalization test for case-1 B: is B related to C11(N), C11(N/e)?

B := [w_e^1 d1d2] D_g(N+e)  (case 1: e touches no marker).
C11(N) := [d1d2] D_g(N);   C11(N/e) := [d1d2] D_g(N/e)  (contract e).

Test candidate identities (exact integer polynomials):
  (a) B == C11(N) + C11(N/e)
  (b) B == C11(N) (+ corrections)
  (c) B == C11(N/e)
  (d) B - C11(N) - C11(N/e) coefficient sign profile
  (e) B - C11(N/e) coefficient sign profile
Report which holds / where negatives sit.

Usage: python research/r1372_renorm.py [trials] [seed] [n]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1341l_second_coeff import Dg_poly


def contract_edges(H, u, v, n):
    """relabel v -> u, drop (u,u) loops, dedup; returns (n-1, newH, relabel)"""
    newH = set()
    for (x, y) in H:
        x2 = u if x == v else x
        y2 = u if y == v else y
        if x2 == y2:
            continue
        newH.add((min(x2, y2), max(x2, y2)))
    # relabel remaining vertices > v down by 1 (keep simple canonical form)
    return sorted(newH)


def C11_of(n, H, g, a, b, y1, y2, e):
    """[d1d2] D_g(N+e) with e coordinate removed; keyed by H-exponents."""
    Dp, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
    out = {}
    for exps, c in Dp.items():
        if exps[len(H)] == 1 and exps[mH] == 1 and exps[mH + 1] == 1:
            key = tuple(exps[:len(H)])
            out[key] = out.get(key, 0) + c
    return {k: v for k, v in out.items() if v != 0}


def B_of(n, H, g, a, b, y1, y2, e):
    """[w_e d1d2] D_g(N+e): keeps e once, star (1,1), keyed by H-exps."""
    Dp, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
    out = {}
    for exps, c in Dp.items():
        if exps[len(H)] == 1 and exps[mH] == 1 and exps[mH + 1] == 1:
            key = tuple(exps[:len(H)])
            out[key] = out.get(key, 0) + c
    return {k: v for k, v in out.items() if v != 0}


def sub(P, Q):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, 0) - v
    return {k: v for k, v in R.items() if v != 0}


def main(trials=10, seed=1372, n=7):
    rnd = random.Random(seed)
    g, a, b, y1, y2 = 6, 0, 1, 2, 3
    ns = [w for w in range(n) if w not in (g, a, b, y1, y2)]
    cnt = dict(a=0, b=0, c=0, other=0)
    for trial in range(trials):
        u, v = sorted(rnd.sample(ns, 2))
        e = (u, v)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(3, 5)))
        # B on N (edge list H, e added inside)
        B = B_of(n, H, g, a, b, y1, y2, e)
        # C11(N): graph N = H + star; use Dg_poly with H + dummy(e not in N)?
        # D_g(N) needs a graph object; pass H and no e.  Then [d1d2].
        Dp, mH = Dg_poly(n, H, g, a, b, [y1, y2])
        C1 = {}
        for exps, c in Dp.items():
            if exps[mH] == 1 and exps[mH + 1] == 1:
                key = tuple(exps[:len(H)])
                C1[key] = C1.get(key, 0) + c
        C1 = {k: v for k, v in C1.items() if v != 0}
        # C11(N/e): contract e -> u; build Hcont, then D_g on (n-1) verts
        Hc = contract_edges(H, u, v, n)
        Dp2, mH2 = Dg_poly(n - 1, [tuple(x) for x in Hc],
                           u, a, b, [y1, y2])
        C2 = {}
        for exps, c in Dp2.items():
            if exps[mH2] == 1 and exps[mH2 + 1] == 1:
                key = tuple(exps[:len(Hc)])
                C2[key] = C2.get(key, 0) + c
        C2 = {k: v for k, v in C2.items() if v != 0}
        # comparisons: keys live in different coordinate systems (different
        # graphs) -- only compare when n equal & same H length; here sizes
        # differ ((5,)->(4,)), so compare VALUES summed (total coefficient)
        vB = sum(B.values())
        v1 = sum(C1.values())
        v2 = sum(C2.values())
        print(f"trial {trial}: H={H} e={e}  B-total={vB}  "
              f"C11(N)={v1}  C11(N/e)={v2}  "
              f"B-(C1+C2)={vB - v1 - v2}  B-C1={vB - v1}  B-C2={vB - v2}")


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1372
    nn = int(sys.argv[3]) if len(sys.argv) > 3 else 7
    main(tr, sd, nn)
