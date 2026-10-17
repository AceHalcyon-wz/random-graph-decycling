# -*- coding: utf-8 -*-
"""R1303d (corrected): class decomposition of C_m  -- exponent-vector version.

T = (u,v,a,b); classes = (sigma, eps), sigma = canonical partition of (u,v,a,b)
by F-components (15 partitions x 2).  For each class, the LEGAL-transversal
layer polynomial e_{sigma,i}(x) and the CONNECTED part conn_{sigma,i}(x) are
explicit (depend only on sigma); disc = e - conn.

C_m = sum_{c1 in eps=1, c0 in eps=0} W_{c1} W_{c0} *
      sum_{i+j=m} [ disc_{c1,i} * e_{c0,j} - disc_{c0,i} * e_{c1,j} ]

where products of x-monomials keep MULTIPLICITY:  x(S1)*x(S2) has exponents
(S1_i + S2_i).  [Earlier version used OR of bitmasks: wrong (D-130).]

Checks:
  G1: class decomposition == direct r1301b counting on 4 different (graph,weights)
  G2: for m >= 5: is P^{(m)}_{c1,c0} identically 0 for EVERY class pair?
      (if yes -> C_m == 0 for m>=5 for ALL weights, structural degree collapse)
  G3: for m=1..4: sign distribution of the coefficients {coef_{m,ex,c1,c0}}
      (coefficient-level test: if ALL coefficients in Q_{m,ex} are <=0, then
      Q_{m,ex} <= 0 unconditionally)
Landed: finiten/r1303d_classdecomp.json
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from decycling.paths import out  # noqa: E402


def canon_partition(labels):
    mp = {}
    out_ = []
    for l in labels:
        if l not in mp:
            mp[l] = len(mp)
        out_.append(mp[l])
    return tuple(out_)


PARTS = sorted({canon_partition((a, b, c, d)) for a in range(4) for b in range(4)
                for c in range(4) for d in range(4)})
PIDX = {p: i for i, p in enumerate(PARTS)}


def class_polys(sigma):
    block = sigma
    pa = (block[2] == block[3])
    e = {i: {} for i in range(5)}
    c = {i: {} for i in range(5)}
    for Smask in range(16):
        pts = [i for i in range(4) if Smask >> i & 1]
        bl = [block[i] for i in pts]
        if len(set(bl)) != len(bl):
            continue
        i = len(pts)
        ex = tuple((Smask >> k) & 1 for k in range(4))
        e[i][ex] = 1
        if pa:
            conn = True
        else:
            ha = any(block[x] == block[2] for x in pts)
            hb = any(block[x] == block[3] for x in pts)
            conn = ha and hb
        if conn:
            c[i][ex] = 1
    d = {i: {ex: 1 for ex in e[i] if ex not in c[i]} for i in range(5)}
    return e, c, d


def poly_mul(P, Q):
    R = {}
    for e1, v1 in P.items():
        for e2, v2 in Q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            R[e] = R.get(e, 0) + v1 * v2
    return R


def poly_add(P, Q, s=1):
    R = dict(P)
    for e, v in Q.items():
        R[e] = R.get(e, 0) + s * v
        if R[e] == 0:
            del R[e]
    return R


def _find(par, x):
    while par[x] != x:
        x = par[x]
    return x


def W_table(nv, E, ei):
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
        eps = (mask >> ei) & 1
        lab = canon_partition((_find(par, 0), _find(par, 2),
                               _find(par, 1), _find(par, 3)))
        W[(PIDX[lab], eps)] = W.get((PIDX[lab], eps), 0) + w
    return W


def Cm_from_W(W, POLY, m_max=9, collect_pairs=False):
    Cm = {}
    pairs = {}
    for c1 in range(15):
        for c0 in range(15):
            w1 = W.get((c1, 1), 0)
            w0 = W.get((c0, 0), 0)
            if w1 == 0 or w0 == 0:
                continue
            e1p, _, d1 = POLY[c1]
            e0p, _, d0 = POLY[c0]
            for m in range(m_max):
                Pm = {}
                for i in range(5):
                    j = m - i
                    if not (0 <= j <= 4):
                        continue
                    Pm = poly_add(Pm, poly_mul(d1[i], e0p[j]), 1)
                    Pm = poly_add(Pm, poly_mul(d0[i], e1p[j]), -1)
                for ex, co in Pm.items():
                    Cm.setdefault(m, {})
                    Cm[m][ex] = Cm[m].get(ex, 0) + co * w1 * w0
                    if collect_pairs:
                        pairs.setdefault((m, ex), []).append((c1, c0, co))
    return Cm, pairs


def main():
    from fractions import Fraction as Fr
    from r1301b_ray_ladder import ray_coeffs
    POLY = {PIDX[p]: class_polys(p) for p in PARTS}
    # ---- G2: per-pair check for m>=5 (structural-or-not, weight-independent)
    zero_pairs_m5 = True
    detail = []
    for m in (5, 6, 7, 8):
        nonzero_pairs = 0
        for c1 in range(15):
            for c0 in range(15):
                e1p, _, d1 = POLY[c1]
                e0p, _, d0 = POLY[c0]
                Pm = {}
                for i in range(5):
                    j = m - i
                    if not (0 <= j <= 4):
                        continue
                    Pm = poly_add(Pm, poly_mul(d1[i], e0p[j]), 1)
                    Pm = poly_add(Pm, poly_mul(d0[i], e1p[j]), -1)
                if Pm:
                    nonzero_pairs += 1
                    if m == 5 and len(detail) < 12:
                        detail.append({"c1": PARTS[c1], "c0": PARTS[c0],
                                       "P": len(Pm)})
        print("m=%d: class pairs with NONZERO P: %d / 225" % (m, nonzero_pairs),
              flush=True)
        if m == 5 and nonzero_pairs:
            zero_pairs_m5 = False
    # ---- G1: multi-graph gate
    tests = []
    # K42e0
    tests.append((6, [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4),
                      (0, 5), (1, 5), (2, 5), (3, 5)],
                  [100, 100, 1000, 100, 1000, 100, 10, 10, 100], 0, 1, 3,
                  [100, 5, 1, 2]))
    # K43e0
    tests.append((7, [(0, 2), (0, 4), (1, 4), (2, 4), (3, 4), (0, 5), (1, 5),
                      (2, 5), (3, 5), (0, 6), (1, 6), (2, 6), (3, 6)],
                  [1, 2, 1, 3, 1, 4, 1, 2, 1, 2, 5, 2, 3], 0, 1, 3,
                  [2, 3, 1, 4]))
    # a random n=7 net, T={0,1,2,3} as (u,v,a,b)={0,2,1,3}: e=(0,2), terminals 1,3
    tests.append((7, [(0, 2), (0, 4), (1, 4), (1, 5), (2, 5), (3, 5), (3, 6),
                      (0, 6), (2, 4)],
                  [2, 3, 1, 4, 2, 2, 3, 1, 5], 0, 1, 3, [3, 2, 2, 1]))
    gate = True
    for (nv, EN, wv, ei, ta, tb, x0v) in tests:
        E = [(u, v, w) for (u, v), w in zip(EN, wv)]
        x0s = [x0v[0], x0v[2], x0v[1], x0v[3]]
        W = W_table(nv, E, ei)
        Cm, _ = Cm_from_W(W, POLY, m_max=9)

        def xval(ex):
            v = 1
            for i, c in enumerate(ex):
                v *= x0s[i] ** c
            return v
        vals = {m: sum(co * xval(ex) for ex, co in d.items())
                for m, d in Cm.items()}
        Ef = [(u, v, Fr(w)) for (u, v), w in zip(EN, wv)]
        Cref, buck = ray_coeffs(nv, Ef, ei, ta, tb, (0, 1, 2, 3),
                                tuple(Fr(x) for x in x0v))
        ref = {m: int(Cref.get(m, 0)) for m in range(9)}
        ok = all(vals.get(m, 0) == ref[m] for m in range(9))
        gate = gate and ok
        print("gate case:", ok, {m: vals.get(m, 0) for m in range(0, 7)}, flush=True)
    # ---- G3: coefficient sign distribution for m=1..4
    from collections import Counter
    sig = {}
    for m in range(1, 5):
        allc = Counter()
        worst = []
        for c1 in range(15):
            for c0 in range(15):
                e1p, _, d1 = POLY[c1]
                e0p, _, d0 = POLY[c0]
                Pm = {}
                for i in range(5):
                    j = m - i
                    if not (0 <= j <= 4):
                        continue
                    Pm = poly_add(Pm, poly_mul(d1[i], e0p[j]), 1)
                    Pm = poly_add(Pm, poly_mul(d0[i], e1p[j]), -1)
                for ex, co in Pm.items():
                    allc["pos" if co > 0 else ("neg" if co < 0 else "zero")] += 1
                    if co > 0:
                        worst.append((c1, c0, ex, co))
        sig[m] = dict(allc)
        print("m=%d coefficient signs:" % m, dict(allc),
              " (positive coefficients exist: %d)" % len(worst), flush=True)
        sig["m%d_pos_examples" % m] = worst[:8]
    data = {"gate": gate, "m5plus_all_pairs_zero": zero_pairs_m5,
            "m5_detail": detail, "coef_signs": {str(k): v for k, v in sig.items()}}
    fn = out("finiten", "r1303d_classdecomp.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1,
                  default=lambda o: str(o))
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
