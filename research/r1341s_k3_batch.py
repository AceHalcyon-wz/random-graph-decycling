# -*- coding: utf-8 -*-
"""
R1341-S -- batch verification of K-3 and K-5 with the FIXED dict engine.

K-3:  C_{2 e_y}(d_y' : y' ne y)  ==  D_y( H^[y] )          (transported D)
K-5:  C_{e_y}(d_y' : y' ne y)    ==  2 Z(H^[y]) * II_y(H^[y])
where H^[y] = H + { (y, y') : y' in M \\ {y} }  (edge weights kept symbolic).

Weights: every edge is a formal variable (dict engine).
Mappings: Dg_poly keys have length mH+2 (H-edges, d_y1, d_y2);
          H^[y1]-polynomials have length mH+1 (H-edges, (y1,y2)-edge).
Embedding: (e_0..e_{mH-1}, [0], e_{mH}) for the (y1,y2) exponent.

Usage: python research/r1341s_k3_batch.py exh 5
"""
import sys
import itertools
import random
from collections import Counter

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly
from r1341b_level3_lowerbound import D_poly, build, pmulpoly


def embed_Ht_to_Dg(P, mH):
    """map keys (mH+1) -> (mH+2) by inserting a 0 in the d_y1 slot."""
    out = {}
    for e, c in P.items():
        ev = list(e[:mH]) + [0, e[mH]]
        out[tuple(ev)] = out.get(tuple(ev), 0) + c
    return out


def slice_d(P, mH, k):
    """keep only keys whose d_y1 exponent == k (full d_y2 dependence)."""
    return {e: c for e, c in P.items() if e[mH] == k}


def proj(P, slot):
    """drop coordinate `slot` from all keys (align d_y1 slots)."""
    out = {}
    for e, c in P.items():
        ev = e[:slot] + e[slot + 1:]
        out[ev] = out.get(ev, 0) + c
    return out


def check(n, H_edges, g, a, b, y1, y2):
    mH = len(H_edges)
    Dg, _ = Dg_poly(n, H_edges, g, a, b, [y1, y2])
    C20 = slice_d(Dg, mH, 2)
    C10 = slice_d(Dg, mH, 1)
    C00 = {e: c for e, c in Dg.items() if e[mH] == 0 and e[mH + 1] == 0}

    Ht = list(H_edges) + [(y1, y2)]
    Dt = D_poly(n, Ht, y1, a, b)
    Dt_emb = embed_Ht_to_Dg(Dt, mH)

    out = build(n, Ht, y1, a, b)
    S, Ta, Tb, P, J, Z = out
    ZP = pmulpoly(Z, P)
    ZP2 = {e: 2 * c for e, c in ZP.items()}
    ZP2_emb = embed_Ht_to_Dg(ZP2, mH)

    res = {}
    res['K3'] = (proj(C20, mH) == proj(Dt_emb, mH))
    res['K5'] = (proj(C10, mH) == proj(ZP2_emb, mH))
    res['C00_eq_ZZc'] = None  # separate check below
    # C00 = Z(H) * Zc(H):  build on H with shared vertex g? Use build(H, y1?)...
    # C00 = D with g isolated -> equals Zc(H)*Z(H) where H = N - g.
    # compute Zc,Z of H directly:
    Hn = list(H_edges)
    # forests of H: total Z_H and a~b-conn Zc via build with a dummy shared vertex?
    # easier: build(n, Hn, y1, a, b) returns S',Ta',... whose Z is Z(H).
    S2, Ta2, Tb2, P2, J2, Z2 = build(n, Hn, y1, a, b)
    # Zc(H) = P2 + J2 (a~b in the partition w.r.t. {y1,a,b})
    ZcH = {}
    for src in (P2, J2):
        for e, c in src.items():
            ZcH[e] = ZcH.get(e, 0) + c
    ZZc = pmulpoly(Z2, ZcH)
    ZZc_emb = {e + (0, 0): c for e, c in ZZc.items()}
    res['C00_eq_ZZc'] = (C00 == ZZc_emb)
    return res


def mode_exh(nmax=5, seed=31):
    rnd = random.Random(seed)
    stat = Counter()
    fails = []
    for n in range(4, nmax + 1):
        allp = list(itertools.combinations(range(n), 2))
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            if len(rest) < 4:
                continue
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for m in range(1, min(7, len(free)) + 1):
                for eset in itertools.combinations(free, m):
                    if m >= 6 and rnd.random() > 0.4:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        r = check(n, list(eset), g, a, b, y1, y2)
                        for k, v in r.items():
                            stat[(k, v)] += 1
                        if not all(r.values()) and len(fails) < 8:
                            fails.append((n, eset, (g, a, b, y1, y2), r))
    for k in sorted(stat, key=str):
        print(k, stat[k])
    for f in fails:
        print("FAIL:", f[:3], {k: v for k, v in f[3].items() if not v})
    return stat


if __name__ == "__main__":
    mode_exh(int(sys.argv[2]) if len(sys.argv) > 2 else 5)
