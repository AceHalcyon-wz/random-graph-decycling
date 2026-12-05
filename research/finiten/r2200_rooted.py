# -*- coding: utf-8 -*-
"""R2200 -- the ROOTED class counts and their determinantal identity.

Matrix-forest theorem: for M = I + t*L_H,
  det(M) = sum over rooted forests F of (prod_{components C}|C|) t^{|F|},
  adj(M)_{ij} = sum over rooted 2-forests separating i,j of (prod |C|) t^{|F|}.
So the ROOTED class counts (weight w(F)=prod|C|) are the natural objects for
a determinantal certificate.  Define
  T_c^root = (N^r+B^r+C^r)(N^r+A^r+C^r) - N^r (N^r+A^r+B^r+C^r+E^r).
Test whether T_c^root (or its ratio with det(M)^k) equals a 2x2 minor of
adj(M)_{TT} or det(M)*det(M_hat{0,1}) -- if yes, positive definiteness of
M^{-1} gives an explicit certificate for the ROOTED version of Kahn k=2,
and the unrooted T_c could then be attacked by the root-weight gap.

Exact symbolic arithmetic throughout.
Output: decycling_results/finiten/r2200_rooted.json
"""
import io
import itertools
import json
import os

import sympy as sp

t = sp.symbols('t', nonnegative=True)
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2200_rooted.json')


def rooted_class_counts(nv, edges):
    m = len(edges)
    out = {k: sp.Integer(0) for k in 'nabce'}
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
        # component sizes -> root weight prod|C|
        sizes = {}
        for v in range(nv):
            r = find(v)
            sizes[r] = sizes.get(r, 0) + 1
        w = 1
        for s in sizes.values():
            w *= s
        deg = mask.bit_count()
        ru, rv, rw = find(0), find(1), find(2)
        cl = ('e' if ru == rv == rw else 'a' if ru == rv else
              'b' if rv == rw else 'c' if ru == rw else 'n')
        out[cl] += w * t**deg
    return {k: sp.expand(val) for k, val in out.items()}


def minor(M, dr, dc):
    kr = [i for i in range(M.rows) if i not in dr]
    kc = [j for j in range(M.cols) if j not in dc]
    return sp.expand(M.extract(kr, kc).det(method='berkowitz'))


def coeffs(e):
    return [int(x) for x in sp.Poly(e, t).all_coeffs()[::-1]]


def analyse(nv, edges, tag):
    M = sp.eye(nv)
    for (i, j) in edges:
        M[i, i] += t; M[j, j] += t
        M[i, j] -= t; M[j, i] -= t
    detM = sp.expand(M.det(method='berkowitz'))
    A = {}
    for i in range(3):
        for j in range(3):
            A[(i, j)] = sp.expand(((-1)**(i + j)) * minor(M, [j], [i]))
    cc = rooted_class_counts(nv, edges)
    N, a, b, c, e = (cc[k] for k in 'nabce')
    Z = N + a + b + c + e
    Troot = sp.expand((N + b + c) * (N + a + c) - N * Z)
    mins = {}
    for (i, j) in ((0, 1), (0, 2), (1, 2)):
        mins['%d%d' % (i, j)] = sp.expand(A[(i, i)] * A[(j, j)] - A[(i, j)]**2)
    jac_rhs = sp.expand(detM * minor(M, [0, 1], [0, 1]))
    # determinant of the 3x3 terminal adjugate block
    detA = sp.expand(sp.Matrix([[A[(i, j)] for j in range(3)]
                                for i in range(3)]).det(method='berkowitz'))
    rel = []
    for k in (0, 1, 2):
        lhs = sp.expand(Troot * detM**k)
        for name, rhs in list(mins.items()) + [('detA', detA), ('jac', jac_rhs)]:
            if rhs == 0:
                continue
            try:
                q = sp.cancel(lhs / rhs)
                pq = sp.Poly(q, t)
                rel.append(dict(k=k, target=name, polynomial=True,
                                ratio=[str(x) for x in pq.all_coeffs()[::-1]]))
            except Exception:
                pass
    return dict(tag=tag, n=nv, m=len(edges),
                detM=coeffs(detM),
                rooted_Z1=coeffs(N), rooted_Z=coeffs(Z),
                T_rooted=coeffs(Troot),
                T_rooted_nonneg=all(x >= 0 for x in sp.Poly(Troot, t).all_coeffs()),
                adj_diag=[coeffs(A[(i, i)]) for i in range(3)],
                minors={k: coeffs(v) for k, v in mins.items()},
                jac=coeffs(jac_rhs), detA=coeffs(detA),
                exact_relations=rel, n_exact=len(rel))


graphs = []
for name, nv, E in [
    ('K4', 4, list(itertools.combinations(range(4), 2))),
    ('diamond', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]),
    ('C4', 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    ('K33', 6, [(i, j) for i in range(3) for j in range(3, 6)]),
    ('W4', 5, [(0, 1), (1, 2), (2, 3), (3, 0)] + [(4, i) for i in range(4)]),
    ('K5', 5, list(itertools.combinations(range(5), 2))),
]:
    graphs.append(analyse(nv, E, name))

payload = dict(
    title='R2200 rooted class counts and determinantal certificate test',
    summary=dict(graphs=len(graphs),
                 T_rooted_nonneg=sum(1 for g in graphs if g['T_rooted_nonneg']),
                 graphs_with_exact_relation=sum(1 for g in graphs if g['n_exact']),
                 total_exact=sum(g['n_exact'] for g in graphs)),
    graphs=graphs,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1, default=str)
for g in graphs:
    print('  %-9s detM=%s T_root=%s nonneg=%s exact=%d'
          % (g['tag'], g['detM'][:6], g['T_rooted'][:7],
             g['T_rooted_nonneg'], g['n_exact']))
    for r in g['exact_relations'][:3]:
        print('      k=%d target=%s ratio=%s' % (r['k'], r['target'],
                                                 r['ratio'][:8]))
print('JSON ->', OUT)
