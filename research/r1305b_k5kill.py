# -*- coding: utf-8 -*-
"""R1305b: kill the m=5 remnant (8 activatable pairs) + independent re-check of m=6.

Facts established:
  * m>=7: C_m == 0 by layer vanishing (A1_3=0, A1_4=0, A0_4=0, E1_4=0 on
    effective classes; verified in r1305a Part A).
  * m=6 : all 10 nonzero class-pairs are NON-activatable (W1*W0 == 0 for every
    graph), while P^(6) vanishes on all 50 activatable pairs
    => C_6 == 0 identically.
  * m=5 : 54 nonzero pairs, 8 of them activatable -> needs the real cancellation.

This script:
 (1) lists the 8 activatable m=5 pairs (sigma1, sigma0) with their P polynomials;
 (2) for several graphs computes W1*W0 for these 8 pairs (exact ints);
 (3) builds S(x) = sum over the 8 pairs of W1*W0*P^(5)(x) as a polynomial in
     exponent-vectors and checks whether S(x) == 0 identically (per graph);
     also checks S(x0) = C_5(x0) against the direct ray computation;
 (4) independent re-check: P^(6) == 0 on all 50 activatable pairs (fresh code
     path); and P^(6) nonzero pairs are all non-activatable.
Landed: finiten/r1305b_k5kill.json
"""
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from decycling.paths import out  # noqa: E402
from r1303d_classdecomp import (PARTS, PIDX, class_polys, poly_mul, poly_add,
                                _find, canon_partition)  # noqa: E402
from r1301b_ray_ladder import ray_coeffs  # noqa: E402

POLY = {PIDX[p]: class_polys(p) for p in PARTS}
EFF1 = [i for i, p in enumerate(PARTS) if p[0] == p[1]]
EFF0 = [i for i, p in enumerate(PARTS) if p[0] != p[1]]


def Pof(m, c1, c0):
    e1p, _, d1 = POLY[c1]
    e0p, _, d0 = POLY[c0]
    Pm = {}
    for i in range(5):
        j = m - i
        if not (0 <= j <= 4):
            continue
        Pm = poly_add(Pm, poly_mul(d1[i], e0p[j]), 1)
        Pm = poly_add(Pm, poly_mul(d0[i], e1p[j]), -1)
    return Pm


def Wtab(nv, E):
    W = {}
    for mask in range(1 << len(E)):
        par = list(range(nv))
        ok = True
        w = 1
        for i in range(len(E)):
            if mask >> i & 1:
                u, v, ww = E[i]
                ru, rv = _find(par, u), _find(par, v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w *= ww
        if not ok:
            continue
        eps = (mask >> 0) & 1
        lab = canon_partition((_find(par, 0), _find(par, 2),
                               _find(par, 1), _find(par, 3)))
        W[(PIDX[lab], eps)] = W.get((PIDX[lab], eps), 0) + w
    return W


def main():
    out_rows = {}
    # (1) the 8 activatable m=5 pairs
    act5 = [(c1, c0) for c1 in EFF1 for c0 in EFF0 if Pof(5, c1, c0)]
    print("activatable m=5 pairs:", len(act5), flush=True)
    for (c1, c0) in act5:
        Pm = Pof(5, c1, c0)
        print("  ", PARTS[c1], PARTS[c0], " terms=", len(Pm),
              " exs=", sorted(Pm.keys())[:4], flush=True)
    # (4) independent re-check m=6
    bad6 = [(c1, c0) for c1 in EFF1 for c0 in EFF0 if Pof(6, c1, c0)]
    print("activatable m=6 pairs with nonvanishing P:", len(bad6), flush=True)
    nz6_all = [(c1, c0) for c1 in range(15) for c0 in range(15) if Pof(6, c1, c0)]
    nz6_act = [p for p in nz6_all if p[0] in EFF1 and p[1] in EFF0]
    print("all m=6 nonzero pairs:", len(nz6_all),
          "; activatable among them:", len(nz6_act), flush=True)
    # (2)(3) per-graph W products and S(x) polynomial
    rng = random.Random(13051)
    tests = []
    EN0 = [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4), (0, 5), (1, 5), (2, 5), (3, 5)]
    tests.append(("K42e0-u", 6, EN0, [1] * 9))
    tests.append(("counter-g", 6, [(0, 2), (1, 4), (2, 5), (3, 4), (0, 4), (1, 2)],
                  [3, 1, 3, 3, 3, 2]))
    for rep in range(4):
        nv = rng.choice([6, 7])
        EN = [(0, 2)]
        pool = [(u, v) for u in range(4) for v in range(4, nv)]
        rng.shuffle(pool)
        EN += pool[:rng.randint(3, 6)]
        EN += [(a, b) for (a, b) in [(0, 1), (1, 2), (2, 3), (0, 3)] if rng.random() < 0.4]
        tests.append(("rnd%d_%d" % (nv, rep), nv, EN, [rng.choice([1, 2, 3]) for _ in EN]))
    results = []
    for (name, nv, EN, wts) in tests:
        E = [(u, v, w) for (u, v), w in zip(EN, wts)]
        W = Wtab(nv, E)
        # W1*W0 for the 8 pairs
        wprod = []
        for (c1, c0) in act5:
            w1 = W.get((c1, 1), 0)
            w0 = W.get((c0, 0), 0)
            wprod.append(w1 * w0)
        # S(x) = sum wprod * P  as exponent-vector polynomial
        S = {}
        for (c1, c0), wp in zip(act5, wprod):
            if wp == 0:
                continue
            Pm = Pof(5, c1, c0)
            for ex, co in Pm.items():
                S[ex] = S.get(ex, 0) + co * wp
        S = {ex: co for ex, co in S.items() if co != 0}
        # direct C_5 at a random x0 for cross-check
        x0 = [Fr(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(4)]
        Cx, _ = ray_coeffs(nv, E, 0, 1, 3, (0, 1, 2, 3), tuple(x0))
        c5_direct = Cx.get(5, 0)
        c5_from_S = sum(co * (x0[0]**ex[0]) * (x0[1]**ex[1]) * (x0[2]**ex[2]) * (x0[3]**ex[3])
                        for ex, co in S.items())
        row = {"name": name, "wprod": wprod, "S_terms": len(S),
               "S_is_zero": len(S) == 0, "c5_direct": str(c5_direct),
               "c5_from_S": str(c5_from_S), "match": c5_from_S == c5_direct}
        print(json.dumps({k: v for k, v in row.items() if k != "wprod"},
                         ensure_ascii=False)[:200], flush=True)
        if wprod:
            print("   wprod:", wprod, flush=True)
        results.append(row)
    data = {"act5_pairs": [[PARTS[c1], PARTS[c0]] for (c1, c0) in act5],
            "m6_activatable_nonzero": len(bad6),
            "m6_all_nonzero": len(nz6_all), "m6_act_among_nz": len(nz6_act),
            "rows": results}
    fn = out("finiten", "r1305b_k5kill.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1, default=str)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
