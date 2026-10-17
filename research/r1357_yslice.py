# -*- coding: utf-8 -*-
"""
R1357 (v2) -- K-3 exchange with the e-coefficient + w-slice positivity.

Corrected口径 (vs r1349a's broken ok20 gate -- different coordinate spaces):

(C1) K-3 commutes with the e-first-coefficient at the (2,0) star-key:
       [w_e^1 d1^2 d2^0] D_g(N+e)  ==  [w_e^1] D_{y1}(H + e)
     (both sides as polynomials in the H-edge weights; the R1349-b ladder
     at j=0, plus one edge insertion.)

(C2) w-slice positivity:  [w_e^1] D_{y1}(H + {y1y2; w} + e), split by the
     exponent of the edge (y1,y2), has every slice coefficientwise >= 0.

Usage: python research/r1357_yslice.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


def norm(P):
    return {e: c for e, c in P.items() if c != 0}


def split_by_idx(P, idx):
    out = {}
    for e, c in P.items():
        j = e[idx]
        rest = e[:idx] + e[idx + 1:]
        out.setdefault(j, {})
        out[j][rest] = out[j].get(rest, 0) + c
    return {k: norm(v) for k, v in out.items()}


def main(trials=60, seed=1357):
    rnd = random.Random(seed)
    n = 7
    g = 6
    ok1 = fail1 = 0
    slice_neg = 0
    slice_min = {}
    slice_min_global = 10 ** 9
    ex = []
    for trial in range(trials):
        pool = [w for w in range(6)]
        a, b, y1, y2 = rnd.sample(pool, 4)
        free_pairs = [p for p in itertools.combinations(range(6), 2)
                      if not (set(p) & {a, b})]
        if not free_pairs:
            continue
        e = rnd.choice(free_pairs)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(2, 5)))
        # LHS: D_g(N+e) with star neighbors y1,y2 -> key (2,0), e-coeff
        Dp, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
        lhs = {}
        for exps, c in Dp.items():
            if exps[len(H)] == 1 and exps[mH] == 2 and exps[mH + 1] == 0:
                key = exps[:len(H)]
                lhs[key] = lhs.get(key, 0) + c
        lhs = norm(lhs)
        # RHS: D_{y1}(H + e), e-coefficient (center y1, no star list)
        D2, m2 = Dg_poly(n, H + [e], y1, a, b, [])
        assert m2 == len(H) + 1
        rhs = {}
        for exps, c in D2.items():
            if exps[len(H)] == 1:
                key = exps[:len(H)]
                rhs[key] = rhs.get(key, 0) + c
        rhs = norm(rhs)
        if lhs == rhs:
            ok1 += 1
        else:
            fail1 += 1
            if fail1 <= 3:
                print("C1-FAIL:", H, e, (a, b, y1, y2),
                      "lhs", len(lhs), "rhs", len(rhs))
        # C2: w-slices of [w_e^1]D_{y1}(H + {y1y2;w} + e)
        Hp = H + [(y1, y2)]
        D3, m3 = Dg_poly(n, Hp + [e], y1, a, b, [])
        rhs2 = {}
        for exps, c in D3.items():
            if exps[len(Hp)] == 1:
                key = exps[:len(Hp)] + exps[len(Hp) + 1:]
                rhs2[key] = rhs2.get(key, 0) + c
        rhs2 = norm(rhs2)
        lv = split_by_idx(rhs2, len(H))     # (y1,y2) at index len(H)
        for j, sl in lv.items():
            mn = min(sl.values()) if sl else 0
            if j not in slice_min or mn < slice_min[j]:
                slice_min[j] = mn
            if mn < 0:
                slice_neg += 1
                if len(ex) < 4:
                    ex.append((H, e, (a, b, y1, y2), j, mn))
            slice_min_global = min(slice_min_global, mn)
    print(f"== R1357v2: C1 (K-3 x e-coeff @ j=0) ok {ok1}, fail {fail1} ==")
    print("C2 w-slices: neg-slices", slice_neg,
          "min per slice-index", dict(sorted(slice_min.items())),
          "global min", slice_min_global)
    for t in ex:
        print("slice-NEG example:", t)


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1357
    main(tr, sd)
