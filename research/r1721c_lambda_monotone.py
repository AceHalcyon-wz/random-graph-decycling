# -*- coding: utf-8 -*-
"""R1721-C: (i) matrix-forest identity at lambda=1 with the correct exponent,
(ii) per-pair monotonicity of  lambda -> Cov(1_e,1_f)  for the size-biased family

    mu_lambda(A)  propto  t^{|A|} prod_{C} |C|^lambda .

If the map is nondecreasing in lambda for every pair, then
Cov_{lambda=0} <= Cov_{lambda=1} <= 0, and Kahn k=2 follows from the
determinant case lambda=1 (log det is concave in the edge weights).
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


def comp_sizes(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            a, b = find(u), find(v)
            if a == b:
                return None
            par[a] = b
    sz = {}
    for v in range(n):
        r = find(v)
        sz[r] = sz.get(r, 0) + 1
    return list(sz.values())


def mf_check(n, edges, s):
    """sum_F s^|F| prod_C |C|  vs  s^n det(L + I/s)."""
    total = Fraction(0)
    m = len(edges)
    for mask in range(1 << m):
        cs = comp_sizes(n, edges, mask)
        if cs is None:
            continue
        w = s ** bin(mask).count('1')
        for c in cs:
            w *= c
        total += w
    L = np.zeros((n, n))
    for (u, v) in edges:
        L[u, u] += 1
        L[v, v] += 1
        L[u, v] -= 1
        L[v, u] -= 1
    rhs = float(s) ** n * np.linalg.det(L + (1.0 / float(s)) * np.eye(n))
    return total, rhs


def covs(n, edges, t, lam):
    m = len(edges)
    w = {}
    Z = 0.0
    for mask in range(1 << m):
        cs = comp_sizes(n, edges, mask)
        if cs is None:
            continue
        x = float(t) ** bin(mask).count('1')
        for c in cs:
            x *= c ** lam
        w[mask] = x
        Z += x
    p = [0.0] * m
    for mask, x in w.items():
        for i in range(m):
            if mask >> i & 1:
                p[i] += x
    p = [v / Z for v in p]
    out = {}
    for i, j in itertools.combinations(range(m), 2):
        s = 0.0
        for mask, x in w.items():
            if (mask >> i & 1) and (mask >> j & 1):
                s += x
        out[(i, j)] = s / Z - p[i] * p[j]
    return out


def main():
    rng = random.Random(8)
    print("matrix-forest identity  sum_F s^|F| prod|C|  =  s^n det(L + I/s) :")
    for (n, edges) in [(4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
                       (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)])]:
        for s in (Fraction(1), Fraction(2), Fraction(1, 2)):
            tot, rhs = mf_check(n, edges, s)
            print("   n=%d m=%d s=%s  sum=%s  rhs=%.10g  %s"
                  % (n, len(edges), s, tot, rhs,
                     "OK" if abs(float(tot) - rhs) < 1e-7 * max(1.0, abs(rhs)) else "MISMATCH"))

    print("\nper-pair lambda-monotonicity (violations = pairs where Cov decreases with lambda):")
    tests = [("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
             ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
             ("W4", 5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1)]),
             ("C5+chord", 5, [(i, (i + 1) % 5) for i in range(5)] + [(0, 2)]),
             ("Q3", 8, [(v, v ^ (1 << k)) for v in range(8) for k in range(3) if v < (v ^ (1 << k))]),
             ("cubic6", 6, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 4), (3, 5), (4, 5)])]
    lams = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4]
    rec = []
    for (tag, n, edges) in tests:
        viol = 0
        tot = 0
        worst = None
        for t in (0.5, 1.0, 2.0, 5.0):
            series = [covs(n, edges, t, lam) for lam in lams]
            for key in series[0]:
                tot += 1
                diffs = [series[k + 1][key] - series[k][key] for k in range(len(lams) - 1)]
                if min(diffs) < -1e-12:
                    viol += 1
                    if worst is None or min(diffs) < worst[0]:
                        worst = (min(diffs), t, key, [series[k][key] for k in range(len(lams))])
        print("  %-9s pairs*t = %3d   violations = %d%s"
              % (tag, tot, viol, "" if worst is None else "  worst drop %.3g" % worst[0]), flush=True)
        rec.append(dict(tag=tag, tot=tot, viol=viol))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1721c_lambda_monotone.json'), 'w', encoding='utf-8') as fh:
        json.dump(rec, fh, indent=2)


if __name__ == '__main__':
    main()
