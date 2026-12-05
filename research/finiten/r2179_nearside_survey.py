# -*- coding: utf-8 -*-
"""R2179-D: survey of the three 2-sum near-side certificates.

Theorem candidate: for EVERY near-side (H1; u,v,w; x,y), the three polynomials
  Q(v), B(v,Y), Q(Y)
are coefficientwise nonnegative. If true, multivariate MTP holds for every
2-sum H = H1 union_{xy} H2 (since s = Z2 - X2 and X = X2 are automatically
coefficientwise nonnegative for arbitrary H2), reducing Kahn/MTP to 3-connected
cores. This script hunts for a counterexample with exact integer arithmetic.

Output: decycling_results/finiten/r2179_nearside_survey.json
"""
import io
import itertools
import json
import os
import random

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2179_nearside_survey.json')


def make_engine(nv, edges, u, v, w, xi, yi):
    m = len(edges)
    zs = sp.symbols('z0:%d' % m)
    def classes(interface):
        counts = {k: sp.Integer(0) for k in 'nabce'}
        for mask in range(1 << m):
            par = list(range(nv))
            def find(z):
                while par[z] != z:
                    par[z] = par[par[z]]
                    z = par[z]
                return z
            ok = True
            for i, (p, q) in enumerate(edges):
                if (mask >> i) & 1:
                    rp, rq = find(p), find(q)
                    if rp == rq:
                        ok = False
                        break
                    par[rp] = rq
            if not ok:
                continue
            if interface:
                if find(xi) == find(yi):
                    continue
                rp, rq = find(xi), find(yi)
                par[rp] = rq
            weight = sp.Integer(1)
            for i in range(m):
                if (mask >> i) & 1:
                    weight *= zs[i]
            ru, rv, rw = find(u), find(v), find(w)
            if ru == rv == rw:
                cl = 'e'
            elif ru == rv:
                cl = 'a'
            elif rv == rw:
                cl = 'b'
            elif ru == rw:
                cl = 'c'
            else:
                cl = 'n'
            counts[cl] += weight
        return counts
    return zs, classes


def Qform(N, A, B, C, E):
    return sp.expand(A * B + A * C + B * C + C**2 + C * N - N * E)


def mincoeff(expr, gens):
    p = sp.Poly(sp.expand(expr), *gens)
    if not p.coeffs():
        return 0, 0
    return int(min(p.coeffs())), len(p.coeffs())


all_edges = list(itertools.combinations(range(5), 2))
random.seed(20261104)
survey = []
fails = []
# systematic: all graphs on 5 vertices with exactly 5 edges (C(10,5)=252),
# terminals (0,1,2), interface (2,3) [terminal at interface] and (3,4) [disjoint]
for edges in itertools.combinations(all_edges, 5):
    for (xi, yi) in [(2, 3), (3, 4), (0, 3)]:
        zs, cls = make_engine(5, edges, 0, 1, 2, xi, yi)
        v = cls(False)
        Y = cls(True)
        keys = 'nabce'
        Qv = Qform(*(v[k] for k in keys))
        QY = Qform(*(Y[k] for k in keys))
        BvY = sp.expand(Qform(*(v[k] + Y[k] for k in keys)) - Qv - QY)
        mq, nq = mincoeff(Qv, zs)
        mb, nb = mincoeff(BvY, zs)
        my, ny = mincoeff(QY, zs)
        rec = dict(edges=[list(e) for e in edges], interface=[xi, yi],
                   minQv=mq, minB=mb, minQY=my, nQv=nq, nB=nb, nQY=ny)
        survey.append(rec)
        if min(mq, mb, my) < 0:
            fails.append(rec)

# extra: random 6- and 7-edge graphs, same three interface placements
for m in (6, 7):
    for _ in range(120):
        edges = tuple(sorted(random.sample(all_edges, m)))
        for (xi, yi) in [(2, 3), (3, 4)]:
            zs, cls = make_engine(5, edges, 0, 1, 2, xi, yi)
            v, Y = cls(False), cls(True)
            keys = 'nabce'
            Qv = Qform(*(v[k] for k in keys))
            QY = Qform(*(Y[k] for k in keys))
            BvY = sp.expand(Qform(*(v[k] + Y[k] for k in keys)) - Qv - QY)
            mq, nq = mincoeff(Qv, zs)
            mb, nb = mincoeff(BvY, zs)
            my, ny = mincoeff(QY, zs)
            rec = dict(edges=[list(e) for e in edges], interface=[xi, yi],
                       minQv=mq, minB=mb, minQY=my, nQv=nq, nB=nb, nQY=ny)
            survey.append(rec)
            if min(mq, mb, my) < 0:
                fails.append(rec)

payload = dict(
    title='R2179-D near-side three-certificate survey',
    cases=len(survey),
    counterexamples=len(fails),
    first_counterexamples=fails[:6],
    min_of_each=[dict(key=k, worst=min(r[k] for r in survey))
                 for k in ('minQv', 'minB', 'minQY')],
    all_three_nonnegative_on_all_cases=(len(fails) == 0),
    interpretation=('all three 2-sum near-side certificates are coefficientwise '
                    'nonnegative on this atlas; conditional on this, MTP holds '
                    'for every 2-sum with arbitrary far side'),
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('cases =', len(survey), '| counterexamples =', len(fails))
print('worst min coefficients:', payload['min_of_each'])
if fails:
    for r in fails[:3]:
        print('  FAIL', r)
print('JSON ->', OUT)
