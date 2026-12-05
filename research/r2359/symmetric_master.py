# -*- coding: utf-8 -*-
"""R2359-A(ii): symmetric master-matrix search and adjugate positivity.

If A_U is SYMMETRIC then adj(A_U) is symmetric and the Cauchy-Binet
expansion tr(adjA b adjA c) = sum_{i,j} (adjA)_{ij}(adjA)_{ji} b_j c_i
= sum_{i,j} (adjA)_{ij}^2 b_j c_i is coefficientwise nonnegative whenever
adjA has nonnegative coefficients. This is the missing square structure
behind S(A,B). Search the ansatz

  A = I + t diag(w) + sum_e z_e J^{(e)} + sum_e s_e E_{i->j}
                                        + sum_e r_e E_{j->i}

with (s_e, r_e) in {0,1}^2 and J^{(e)} the all-ones 2x2 block, requiring
det(A) = G_U exactly. Report whether a symmetric solution (s_e = r_e = 1)
exists, and the coefficient sign profile of adj(A) for forest U.
"""
import io
import json
import os
import itertools

import sympy as sp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2359_symmetric_master.json')
t = sp.symbols('t')
W = sp.symbols('w0:6')
Zs = sp.symbols('z0:8')
rep = {'sympy': sp.__version__}


def comps(nv, F):
    par = list(range(nv))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for (a, b) in F:
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    d = {}
    for v in range(nv):
        d.setdefault(find(v), []).append(v)
    return list(d.values())


def G_of_U(nv, Ue, forest_only=True):
    G = sp.Integer(0)
    for bits in range(1 << len(Ue)):
        sub = [(bits >> i) & 1 for i in range(len(Ue))]
        F = [Ue[i] for i in range(len(Ue)) if sub[i]]
        if forest_only:
            par = list(range(nv))

            def find(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x

            ok = True
            for (a, b) in F:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            if not ok:
                continue
        gf = sp.prod([1 + t * sum(W[v] for v in B) for B in comps(nv, F)])
        mon = sp.prod([Zs[i] for i in range(len(Ue)) if sub[i]])
        G += gf * mon
    return sp.expand(G)


def build(nv, Ue, sr):
    A = sp.eye(nv) + t * sp.diag(*W[:nv])
    for idx, (i, j) in enumerate(Ue):
        B = sp.zeros(nv, nv)
        for p in (i, j):
            for q in (i, j):
                B[p, q] += 1
        A += Zs[idx] * B
        s, r = sr[idx]
        A[i, j] += s
        A[j, i] += r
    return A


GRAPHS = [
    ('E1', 2, [(0, 1)]),
    ('P2', 3, [(0, 1), (1, 2)]),
    ('P3', 4, [(0, 1), (1, 2), (2, 3)]),
    ('K13', 4, [(0, 1), (0, 2), (0, 3)]),
    ('K3', 3, [(0, 1), (1, 2), (0, 2)]),
    ('C4', 4, [(0, 1), (1, 2), (2, 3), (0, 3)]),
]

rows = []
for name, nv, Ue in GRAPHS:
    G = G_of_U(nv, Ue)
    vars_ = [t] + list(W[:nv]) + list(Zs[:len(Ue)])
    hits, sym_hits = [], []
    for sr in itertools.product(((0, 0), (1, 0), (0, 1), (1, 1)),
                                repeat=len(Ue)):
        A = build(nv, Ue, sr)
        if sp.expand(A.det() - G) == 0:
            hits.append(sr)
            if all(s == r and s == 1 for (s, r) in sr):
                sym_hits.append(sr)
    adj_positive = None
    if sym_hits:
        A = build(nv, Ue, sym_hits[0])
        adj = A.adjugate()
        bad = 0
        for i in range(nv):
            for j in range(nv):
                P = sp.Poly(sp.expand(adj[i, j]), *vars_)
                bad += sum(1 for c in P.coeffs() if c < 0)
        adj_positive = {'n_negative_entries': bad,
                        'adj_symmetric': adj == adj.T,
                        'adj_trace_terms': len(sp.Poly(adj.trace(), *vars_).terms())}
    rows.append({'graph': name, 'n_vertices': nv, 'n_edges': len(Ue),
                 'n_ansatze': 4 ** len(Ue), 'n_hits': len(hits),
                 'n_symmetric_hits': len(sym_hits),
                 'symmetric_example': [list(x) for x in sym_hits[0]] if sym_hits else None,
                 'adjugate': adj_positive})
    print('SYMM', name, 'hits', len(hits), 'sym', len(sym_hits),
          'adj', adj_positive, flush=True)

rep['rows'] = rows
rep['any_symmetric_master'] = any(x['n_symmetric_hits'] > 0 for x in rows)
rep['forest_graphs_all_symmetric'] = all(x['n_symmetric_hits'] > 0
                                         for x in rows[:4])

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('any_symmetric_master', rep['any_symmetric_master'],
      'forest_all', rep['forest_graphs_all_symmetric'])
print('OUT', OUT)
