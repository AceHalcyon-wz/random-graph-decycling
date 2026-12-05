# -*- coding: utf-8 -*-
"""R2360-A: test the Plucker/Cauchy-Binet square structure on the master
matrix adjugate, WITHOUT assuming symmetry.

For the R2359-A master matrix A_U (forest U),
  det M_U = U V - G W
          = tr(adjA b adjA c) - det(A) tr(adjA d)      [2-jet Plucker]
and tr(adjA b adjA c) = sum_{i,j} (adjA)_{ij}(adjA)_{ji} b_j c_i.
If every product (adjA)_{ij}(adjA)_{ji} has only nonnegative coefficients
(as a polynomial in t, w_v, z_e), then the square structure survives even
though A_U is NOT symmetric (R2359-A(iii)).

Also check: coefficient signs of adjA entries, of det(A)=G_U, and whether
the diagonal products (adjA)_{ii}^2 dominate the off-diagonal ones.
"""
import io
import json
import os

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2360_adjugate_square.json')
t = sp.symbols('t')
W = sp.symbols('w0:6')
Zs = sp.symbols('z0:8')
rep = {'sympy': sp.__version__}


def build(nv, Ue):
    A = sp.eye(nv) + t * sp.diag(*W[:nv])
    for idx, (i, j) in enumerate(Ue):
        B = sp.zeros(nv, nv)
        for p in (i, j):
            for q in (i, j):
                B[p, q] += 1
        A += Zs[idx] * B
        A[i, j] += 1
    return A


def sign_profile(expr, vars_):
    P = sp.Poly(sp.expand(expr), *vars_)
    cs = P.coeffs()
    return {'n_terms': len(P.terms()),
            'n_negative': sum(1 for c in cs if c < 0),
            'min': int(min(cs)) if cs else 0}


GRAPHS = [
    ('E1', 2, [(0, 1)]),
    ('P2', 3, [(0, 1), (1, 2)]),
    ('P3', 4, [(0, 1), (1, 2), (2, 3)]),
    ('K13', 4, [(0, 1), (0, 2), (0, 3)]),
]

rows = []
for name, nv, Ue in GRAPHS:
    A = build(nv, Ue)
    vars_ = [t] + list(W[:nv]) + list(Zs[:len(Ue)])
    adj = A.adjugate()
    G = sp.expand(A.det())
    pairs, adj_neg, det_neg = [], 0, 0
    for i in range(nv):
        for j in range(nv):
            e = sp.expand(adj[i, j])
            pe = sign_profile(e, vars_)
            adj_neg += pe['n_negative']
            pr = sp.expand(adj[i, j] * adj[j, i])
            pp = sign_profile(pr, vars_)
            pairs.append({'i': i, 'j': j, 'entry_terms': pe['n_terms'],
                          'entry_neg': pe['n_negative'],
                          'product_terms': pp['n_terms'],
                          'product_neg': pp['n_negative'],
                          'product_min': pp['min']})
    pG = sign_profile(G, vars_)
    rows.append({'graph': name, 'n': nv, 'm': len(Ue),
                 'det_terms': pG['n_terms'], 'det_neg': pG['n_negative'],
                 'adj_entries_with_negative': adj_neg,
                 'n_offdiag_products_with_negative':
                     sum(1 for x in pairs if x['i'] != x['j'] and x['product_neg']),
                 'all_products_nonneg': all(x['product_neg'] == 0 for x in pairs),
                 'all_adj_entries_nonneg': adj_neg == 0,
                 'pairs': pairs})
    print('ADJ', name, 'detneg', pG['n_negative'], 'adjneg', adj_neg,
          'allprod_nonneg', rows[-1]['all_products_nonneg'],
          'offdiag_neg', rows[-1]['n_offdiag_products_with_negative'], flush=True)

rep['rows'] = rows
rep['all_products_nonneg'] = all(x['all_products_nonneg'] for x in rows)
rep['all_adj_entries_nonneg'] = all(x['all_adj_entries_nonneg'] for x in rows)
rep['cauchy_binet_square_gate'] = rep['all_products_nonneg']

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('all_products_nonneg', rep['all_products_nonneg'],
      'all_adj_entries_nonneg', rep['all_adj_entries_nonneg'])
print('OUT', OUT)
