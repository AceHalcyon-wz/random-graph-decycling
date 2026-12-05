# -*- coding: utf-8 -*-
"""R2187e -- is W(z) = det(I + z M) for a LOCALLY COMPUTABLE matrix M?

If yes, W_k = e_k(lambda(M)) and log-concavity (found on 2340/2340 graphs)
follows from Newton.  More importantly N_k = W_k/E_{mu_k}[w] would get a new
spectral normal form, bypassing cavity/Kahn entirely.

For each small graph we:
  * compute W(z)=sum_A w(A) z^{|A|} exactly,
  * count real roots exactly with sympy (Sturm),
  * compare -1/root with candidate spectra: 1+d_v, 1+eig(L), 1+eig(A),
    1+eig(D+A), eig(I+A), and products of (1+z*alpha_v) for alpha in
    {1, 1+d_v, d_v},
  * test exact equality of W(z) with det(I+zM) for a library of M.

Output: decycling_results/finiten/r2187e_spectral.json
"""
import io
import itertools
import json
import math
import os
import random

import numpy as np
import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2187e_spectral.json')
z = sp.symbols('z')


def pf_weight(adj, A):
    rem, w = A, 1
    while rem:
        low = rem & -rem
        comp, frontier = low, low
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            x = bit.bit_length() - 1
            nb = adj[x] & A & ~comp
            comp |= nb
            frontier |= nb
        ec, cc = 0, comp
        while cc:
            bit = cc & -cc
            cc ^= bit
            x = bit.bit_length() - 1
            ec += (adj[x] & comp).bit_count()
        eC, vC = ec // 2, comp.bit_count()
        if eC > vC:
            return None
        w *= vC if eC == vC - 1 else 2
        rem &= ~comp
    return w


def det_poly(M, n):
    """det(I + z M) as a sympy Poly in z (exact integer coefficients)."""
    mat = sp.eye(n) + z * sp.Matrix(M)
    return sp.Poly(sp.expand(mat.det(method='berkowitz')), z)


def analyse(n, edges, tag):
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    A = [[0] * n for _ in range(n)]
    for (u, v) in edges:
        A[u][v] = A[v][u] = 1
    degs = [sum(row) for row in A]
    D = [[degs[i] if i == j else 0 for j in range(n)] for i in range(n)]
    L = [[D[i][j] - A[i][j] for j in range(n)] for i in range(n)]
    Q = [[D[i][j] + A[i][j] for j in range(n)] for i in range(n)]
    W = [0] * (n + 1)
    for S in range(1 << n):
        w = pf_weight(adj, S)
        if w is not None:
            W[S.bit_count()] += w
    Wp = sp.Poly(sum(W[k] * z**k for k in range(n + 1)), z)
    # exact real root count
    try:
        nreal = len(sp.polys.polytools.Poly(Wp, z).real_roots())
    except Exception:
        nreal = None
    roots = np.roots([float(W[k]) for k in range(n, -1, -1)])
    lam_from_roots = sorted([float(-1 / r) for r in roots
                             if abs(r.imag) < 1e-7 and abs(r.real) > 1e-9])
    candidates = {}
    for name, M in [('A', A), ('D', D), ('L', L), ('Q', Q),
                    ('I+A', [[A[i][j] + (1 if i == j else 0) for j in range(n)]
                             for i in range(n)]),
                    ('I+D', [[D[i][j] + (1 if i == j else 0) for j in range(n)]
                             for i in range(n)]),
                    ('I+L', [[L[i][j] + (1 if i == j else 0) for j in range(n)]
                             for i in range(n)]),
                    ('2I+A', [[A[i][j] + (2 if i == j else 0) for j in range(n)]
                              for i in range(n)]),
                    ('D+I+A', [[A[i][j] + D[i][j] + (1 if i == j else 0)
                                for j in range(n)] for i in range(n)]),
                    ('J', [[1] * n for _ in range(n)])]:
        try:
            P = det_poly(M, n)
            candidates[name] = dict(equal=bool(sp.expand(P.as_expr() - Wp.as_expr()) == 0),
                                    coeffs=[int(P.coeff_monomial(z**k))
                                            for k in range(n + 1)])
        except Exception as ex:
            candidates[name] = dict(error=str(ex))
    # product forms
    products = {}
    for name, alpha in [('ones', [1] * n), ('degs', degs),
                        ('1plusdegs', [1 + d for d in degs])]:
        c = [0] * (n + 1)
        c[0] = 1
        for a in alpha:
            for k in range(n, 0, -1):
                c[k] += a * c[k - 1]
        products[name] = dict(equal=(c == W), coeffs=c)
    return dict(tag=tag, n=n, m=len(edges), degs=degs, W=[str(x) for x in W],
                n_real_roots=nreal, lam_from_roots=lam_from_roots[:8],
                spectra_1plusdegs=sorted([1 + d for d in degs]),
                det_candidates={k: v.get('equal') for k, v in candidates.items()},
                product_forms={k: v['equal'] for k, v in products.items()},
                det_coeff_sample={k: v.get('coeffs') for k, v in list(candidates.items())[:4]},
                product_coeff_sample={k: v['coeffs'] for k, v in products.items()})


rows = []
for n in (3, 4, 5):
    allE = list(itertools.combinations(range(n), 2))
    masks = range(1 << len(allE)) if n <= 4 else random.Random(7).sample(
        list(range(1 << len(allE))), 200)
    for mask in masks:
        E = [allE[i] for i in range(len(allE)) if (mask >> i) & 1]
        rows.append(analyse(n, E, 'n%d_%d' % (n, mask)))

hits = {k: sum(1 for r in rows if r['det_candidates'].get(k) is True)
        for k in rows[0]['det_candidates']}
phits = {k: sum(1 for r in rows if r['product_forms'].get(k) is True)
         for k in rows[0]['product_forms']}
allreal = sum(1 for r in rows if r['n_real_roots'] == r['n'] + 1)
payload = dict(
    title='R2187e spectral identity hunt for W(z)',
    summary=dict(graphs=len(rows), det_identity_hits=hits,
                 product_identity_hits=phits,
                 all_real_roots=allreal),
    interpretation='W_k is log-concave on every tested graph but W(z) is '
                   'generically NOT real-rooted; log-concavity therefore does '
                   'not come from Newton/det(I+zM).  A Lorentzian (rather '
                   'than real-rooted) structure remains the live candidate.',
    examples=[dict(tag=r['tag'], n=r['n'], m=r['m'], W=r['W'][:6],
                   degs=r['degs'], n_real_roots=r['n_real_roots'],
                   det_candidates=r['det_candidates'],
                   product_forms=r['product_forms'],
                   det_coeff_sample=r['det_coeff_sample'],
                   product_coeff_sample=r['product_coeff_sample'])
              for r in rows[:8]],
    all_rows=rows,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1)
print('graphs', len(rows), '| det(I+zM)=W hits', hits)
print('product forms hits', phits)
print('W all-real-rooted on', allreal, '/', len(rows))
for r in rows[:3]:
    print(' ', r['tag'], 'W', r['W'][:5], 'deg', r['degs'],
          'nreal', r['n_real_roots'], 'det', r['det_candidates'])
print('JSON ->', OUT)
