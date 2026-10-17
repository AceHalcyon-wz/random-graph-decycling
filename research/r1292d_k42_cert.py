# -*- coding: utf-8 -*-
"""R1292d: n=6 例外 (K_{4,2}+02) 的 Delta 多项式与证书结构探索.

框架: X(N,e) = -Delta_{N+ab}(ab, e)  (R1269).
例外: N = K_{4,2}[{0..3}x{4,5}] + (0,2), 终端 (a,b)=(1,3), e=(0,2).
 => G = N + (1,3) = K_{4,2} + {02,13} (10 edges), 计算 Delta_G(13, 02) >= 0 的结构.
Delta = Z_{10} Z_{01} - Z_{00} Z_{11}  (归属: 13 与 02).
输出: 展开项数/负系数统计、数值与 X 对照、退化切片形状.  ASCII only (D-79).
"""
import itertools
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402

import sympy as sp


def forests_g(n, edges):
    m = len(edges)
    out = []
    for sz in range(0, n):
        for comb in itertools.combinations(range(m), sz):
            par = list(range(n))

            def find(x):
                while par[x] != x:
                    x = par[x]
                return x

            ok = True
            for i in comb:
                u, v = edges[i]
                ru, rv = find(u), find(v)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
            if ok:
                out.append(comb)
    return out


def main():
    # G = K_{4,2} + {02, 13}; edges with symbolic weights
    # order: 04,05,14,15,24,25,34,35, 02(idx8), 13(idx9)
    E = [(0, 4), (0, 5), (1, 4), (1, 5),
         (2, 4), (2, 5), (3, 4), (3, 5), (0, 2), (1, 3)]
    n = 6
    m = len(E)
    w = sp.symbols('w0:10', positive=True)
    fl = forests_g(n, E)
    print("forests in G:", len(fl), flush=True)

    Z = {}
    for x in (0, 1):
        for y in (0, 1):
            Z[(x, y)] = sp.Integer(0)
    for comb in fl:
        ww = sp.Integer(1)
        for i in comb:
            ww *= w[i]
        x = 1 if 8 in comb else 0
        y = 1 if 9 in comb else 0
        Z[(x, y)] += ww

    Delta = sp.expand(Z[(1, 0)] * Z[(0, 1)] - Z[(0, 0)] * Z[(1, 1)])
    terms = sp.Poly(Delta, *w).terms()
    neg = [t for t in terms if t[1] < 0]
    pos = [t for t in terms if t[1] > 0]
    print("Delta terms:", len(terms), " pos:", len(pos), " neg:", len(neg), flush=True)
    print("min coeff:", min(t[1] for t in terms), flush=True)

    # numeric cross-check vs X(N,e) with a concrete weight assignment
    Wnum = [2, 1, 4, 3, 2, 1, 4, 3, 2, 5]
    dval = Delta.subs({w[i]: Wnum[i] for i in range(m)})
    print("Delta numeric:", dval, flush=True)

    from research.r1292_digon_gate import X_value, forest_masks_and_conn
    N_edges = [E[i] for i in range(8)] + [E[8]]  # K_{4,2} + 02 (drop 13)
    N2 = [(u, v, None) for (u, v) in N_edges]
    # weights aligned: N edges order 04,05,14,15,24,25,34,35,02 -> idx of 02 is 8
    WN = [F(Wnum[i]) for i in range(9)]
    xv = X_value(n, N2, 8, 1, 3, WN, forest_masks_and_conn(n, N2))
    print("X(N,02) numeric:", xv, "  -Delta:", -dval, flush=True)
    print("identity X = -Delta :", xv == -dval, flush=True)

    # degenerate slices: test a few structured weight families to reveal factorization
    print("== structured slices ==", flush=True)
    # slice 1: all radiating edges equal t, internal 02=s, 13=r
    t, s, r = sp.symbols('t s r', positive=True)
    sub1 = {}
    for i in range(8):
        sub1[w[i]] = t
    sub1[w[8]] = s
    sub1[w[9]] = r
    D1 = sp.factor(Delta.subs(sub1))
    print("slice (all rad = t, 02=s, 13=r):", D1, flush=True)
    # slice 2: pair structure a_i = b_i = t_i
    ti = sp.symbols('t0:4', positive=True)
    sub2 = {w[i]: ti[i // 2] for i in range(8)}
    sub2[w[8]] = s
    sub2[w[9]] = r
    D2 = sp.expand(Delta.subs(sub2))
    print("slice (pairs t_i):", D2, flush=True)
    terms2 = sp.Poly(D2, *ti, s, r).terms()
    print("  terms:", len(terms2), " neg:", sum(1 for x in terms2 if x[1] < 0), flush=True)

    # numeric sampling of Delta over random positive weights (positivity scan)
    import random
    rng = random.Random(7)
    bad = 0
    minval = None
    for _ in range(300):
        sub = {w[i]: F(rng.randint(1, 9)) for i in range(m)}
        v = Delta.subs({w[i]: int(sub[w[i]]) for i in range(m)})
        if v < 0:
            bad += 1
        if minval is None or v < minval:
            minval = v
    print("random scan: neg count:", bad, " min:", minval, flush=True)

    import json
    data = {"obj": "Delta_{K42+02+13}(13,02)",
            "terms": len(terms), "neg_terms": len(neg),
            "min_coeff": str(min(t[1] for t in terms)),
            "numeric_check": {"Delta": str(dval), "X": str(xv), "eq": bool(xv == -dval)},
            "slice_all_t": str(D1), "slice_pairs": {"terms": len(terms2),
                                                    "neg": sum(1 for x in terms2 if x[1] < 0)},
            "random_scan": {"neg": bad, "min": str(minval)}}
    p = out("finiten", "r1292d_k42_cert.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", p, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
