# -*- coding: utf-8 -*-
"""R1717-B: scan Sigma sign vs S sign; test weighted non-edge averages.

Question (GAP-61 / GAP-82): the climbing lemma needs  exists e notin E with
S(U+e) >= S(U).  Since Sigma = sum_e [S(U+e)-S(U)], a *non-negative average*
would already give it.  Here we
  (1) verify the exact identity on a wide random family,
  (2) count instances with Sigma < 0 and record (S, Sigma, #good nonedges),
  (3) test weighted averages with structural weights.
"""
from __future__ import annotations

import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, eta_of  # noqa: E402
from r1717_sigma import (S_of, Sigma_identity, Sigma_direct, nonedges,  # noqa: E402
                         typ, part_of, S_)


def scan(nmax=7, trials=400, seed=5):
    random.seed(seed)
    rows = []
    for _ in range(trials):
        n = random.randint(4, nmax)
        tri = tuple(random.sample(range(n), 3))
        m = random.randint(0, min(2 * n - 4, 11))
        edges = []
        for _ in range(m):
            u = random.randrange(n)
            v = random.randrange(n)
            while v == u:
                v = random.randrange(n)
            edges.append((u, v))
        S0 = S_of(n, edges, tri)
        NE = nonedges(n, edges)
        if not NE:
            continue
        diffs = [S_of(n, edges + [e], tri) - S0 for e in NE]
        rows.append(dict(n=n, m=m, tri=tri, edges=edges, S=S0, NE=NE,
                         diffs=diffs, Sig=sum(diffs),
                         ngood=sum(1 for d in diffs if d >= 0),
                         smin=min(diffs), smax=max(diffs)))
    return rows


def report(rows):
    bad_id = 0
    for r in rows:
        if Sigma_identity(r['n'], r['edges'], r['tri']) != r['Sig']:
            bad_id += 1
    print("identity mismatches: %d / %d" % (bad_id, len(rows)))
    neg = [r for r in rows if r['Sig'] < 0]
    print("Sigma<0 : %d / %d" % (len(neg), len(rows)))
    climb_fail = [r for r in rows if r['ngood'] == 0]
    print("climb failures (no good nonedge): %d / %d" % (len(climb_fail), len(rows)))
    print("\n  S      #rows   #Sigma<0   min Sigma   max Sigma")
    from collections import defaultdict
    agg = defaultdict(lambda: [0, 0, 10 ** 9, -10 ** 9])
    for r in rows:
        a = agg[r['S']]
        a[0] += 1
        a[1] += 1 if r['Sig'] < 0 else 0
        a[2] = min(a[2], r['Sig'])
        a[3] = max(a[3], r['Sig'])
    for k in sorted(agg):
        a = agg[k]
        print("%5d  %6d   %6d   %9d  %9d" % (k, a[0], a[1], a[2], a[3]))
    print("\nexamples with Sigma<0 and S<0:")
    cnt = 0
    for r in rows:
        if r['Sig'] < 0 and r['S'] < 0 and cnt < 8:
            print("  n=%d m=%d S=%d Sigma=%d ngood=%d/%d smin=%d smax=%d"
                  % (r['n'], r['m'], r['S'], r['Sig'], r['ngood'], len(r['NE']),
                     r['smin'], r['smax']))
            cnt += 1


if __name__ == '__main__':
    rows = scan()
    report(rows)
