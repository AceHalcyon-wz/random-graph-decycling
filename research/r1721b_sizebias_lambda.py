# -*- coding: utf-8 -*-
"""R1721-B: size-biased arboreal gas.  Determinant representation and the lambda family.

Weight of a spanning forest F:   t^{|F|} * prod_{C} |C|^lambda .
  lambda = 1 : weighted matrix-forest theorem  sum_F t^{|F|} prod_C |C| = det(L(w)+tI),
               so log of the partition function is concave in the edge weights, hence
               all two-edge covariances are <= 0  (Kahn k=2 PROVED for this model);
  lambda = 0 : the arboreal gas itself (target of Kahn k=2).
This script
  (i)  verifies the matrix-forest identity at lambda = 1,
  (ii) measures the sign of Cov(1_e,1_f) for lambda in a grid (is the sign stable?),
  (iii) reports the smallest lambda at which a positive covariance appears.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def components(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    cnt = n
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            a, b = find(u), find(v)
            if a == b:
                return None
            par[a] = b
            cnt -= 1
    sizes = {}
    for v in range(n):
        r = find(v)
        sizes[r] = sizes.get(r, 0) + 1
    return list(sizes.values())


def moments(n, edges, t, lam):
    """Z, and per-edge / per-pair weights, for weight t^|F| prod |C|^lam."""
    m = len(edges)
    Z = Fraction(0)
    Se = [Fraction(0)] * m
    Sef = {}
    for mask in range(1 << m):
        cs = components(n, edges, mask)
        if cs is None:
            continue
        w = t ** bin(mask).count('1')
        if lam != 0:
            w *= Fraction(1)
            for s in cs:
                w *= Fraction(s) ** lam if isinstance(lam, int) else Fraction(s)
                if not isinstance(lam, int):
                    # fractional lambda: use float
                    pass
        if lam != 0 and not isinstance(lam, int):
            w = Fraction(float(t) ** bin(mask).count('1'))
            for s in cs:
                w *= Fraction(s)
            # fall through with float handled by caller
        Z += w
        for i in range(m):
            if mask >> i & 1:
                Se[i] += w
    return Z, Se


def cov_matrix_fl(n, edges, t, lam):
    """float version, arbitrary real lambda."""
    m = len(edges)
    wt = {}
    Z = 0.0
    for mask in range(1 << m):
        cs = components(n, edges, mask)
        if cs is None:
            continue
        w = float(t) ** bin(mask).count('1')
        for s in cs:
            w *= s ** lam
        wt[mask] = w
        Z += w
    p = [0.0] * m
    for mask, w in wt.items():
        for i in range(m):
            if mask >> i & 1:
                p[i] += w
    p = [x / Z for x in p]
    pef = {}
    for i, j in itertools.combinations(range(m), 2):
        s = 0.0
        for mask, w in wt.items():
            if (mask >> i & 1) and (mask >> j & 1):
                s += w
        pef[(i, j)] = s / Z
    return p, pef


def matrix_forest_check(n, edges, t):
    """det(L + t I) vs sum_F t^{|F|} prod_C |C| (unweighted edges)."""
    m = len(edges)
    total = Fraction(0)
    for mask in range(1 << m):
        cs = components(n, edges, mask)
        if cs is None:
            continue
        w = t ** bin(mask).count('1')
        for s in cs:
            w *= s
        total += w
    L = np.zeros((n, n))
    for (u, v) in edges:
        L[u, u] += 1
        L[v, v] += 1
        L[u, v] -= 1
        L[v, u] -= 1
    det = np.linalg.det(L + float(t) * np.eye(n))
    return total, det


def main():
    rng = random.Random(3)
    rec = []
    print("matrix-forest identity at lambda = 1:")
    for (n, edges) in [(4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
                       (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)])]:
        for t in (1, 2, Fraction(3, 2)):
            tot, det = matrix_forest_check(n, edges, t)
            print("   n=%d m=%d t=%s  sum=%s  det=%.10g  %s"
                  % (n, len(edges), t, tot, det, "OK" if abs(float(tot) - det) < 1e-6 else "MISMATCH"))

    print("\nlambda grid (float), sign of every pair covariance:")
    tests = [("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
             ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
             ("W4", 5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1)]),
             ("C5+chord", 5, [(i, (i + 1) % 5) for i in range(5)] + [(0, 2)]),
             ("Q3", 8, [(v, v ^ (1 << k)) for v in range(8) for k in range(3) if v < (v ^ (1 << k))])]
    lams = [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0]
    for (tag, n, edges) in tests:
        row = []
        for lam in lams:
            worst = -1e18
            for t in (1.0, 2.0, 5.0):
                p, pef = cov_matrix_fl(n, edges, t, lam)
                for (i, j), v in pef.items():
                    c = v - p[i] * p[j]
                    worst = max(worst, c)
            row.append(worst)
        print("  %-9s max_t max_pair Cov at lambda = %s : %s"
              % (tag, lams, ["%.3g" % x for x in row]), flush=True)
        rec.append(dict(tag=tag, lams=lams, worst=row))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1721b_lambda.json'), 'w', encoding='utf-8') as fh:
        json.dump(rec, fh, indent=2)


if __name__ == '__main__':
    main()
