# -*- coding: utf-8 -*-
"""R2199 -- terminal Schur-complement certificate hunt (refines R2198).

Let M = I + t*L_H, terminals T={0,1,2}, R = rest.  Define
  A_TT[i,j] = adj(M)_{ij} = (-1)^{i+j} det(M without row j, col i),
  D_R = det(M_RR) = det(M with terminals deleted),
  S = M_TT - M_TR M_RR^{-1} M_RT  (3x3 Schur complement, rank <=2 by R1857-A).
Matrix-forest theory: adj(M)_{ij} are rooted-forest generating functions, and
  adj(S) = A_TT / D_R  (up to scaling), so 2x2 minors of adj(S) are >=0
because S is positive definite.  If T_c equals one of those minors times a
positive polynomial cofactor, Kahn k=2 gets a DETERMINANTAL certificate valid
for all graphs (including the 3-connected core).

Exact symbolic search over:
  T_c * D_R^k  vs  det(A_TT), and each 2x2 principal minor of A_TT,
  for k=0,1,2, reporting exact rational ratios (or NO-GO).

Output: decycling_results/finiten/r2199_schur.json
"""
import io
import itertools
import json
import os

import sympy as sp

t = sp.symbols('t', nonnegative=True)
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2199_schur.json')


def class_counts(nv, edges):
    m = len(edges)
    zs = sp.symbols('z0:%d' % m)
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
        wt = sp.Integer(1)
        for i in range(m):
            if (mask >> i) & 1:
                wt *= zs[i]
        ru, rv, rw = find(0), find(1), find(2)
        cl = ('e' if ru == rv == rw else 'a' if ru == rv else
              'b' if rv == rw else 'c' if ru == rw else 'n')
        out[cl] += wt
    return {k: sp.expand(val.subs({s: t for s in zs})) for k, val in out.items()}


def minor(M, dr, dc):
    kr = [i for i in range(M.rows) if i not in dr]
    kc = [j for j in range(M.cols) if j not in dc]
    return sp.expand(M.extract(kr, kc).det(method='berkowitz'))


def poly_coeffs(e):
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
            A[(i, j)] = sp.expand(((-1) ** (i + j)) * minor(M, [j], [i]))
    DR = minor(M, [0, 1, 2], [0, 1, 2])
    cc = class_counts(nv, edges)
    N, a, b, c, e = (cc[k] for k in 'nabce')
    Z = N + a + b + c + e
    Tc = sp.expand((N + b + c) * (N + a + c) - N * Z)
    mins = {}
    for (i, j) in ((0, 1), (0, 2), (1, 2)):
        mins['%d%d' % (i, j)] = sp.expand(A[(i, i)] * A[(j, j)] - A[(i, j)] ** 2)
    detA = sp.expand(sp.Matrix([[A[(i, j)] for j in range(3)]
                                for i in range(3)]).det(method='berkowitz'))
    relations = []
    for k in (0, 1, 2):
        lhs = sp.expand(Tc * DR**k)
        for name, rhs in list(mins.items()) + [('detA', detA)]:
            if rhs == 0:
                continue
            q = sp.cancel(lhs / rhs)
            try:
                pq = sp.Poly(q, t)
                relations.append(dict(k=k, minor=name, ratio_is_polynomial=True,
                                      ratio_coeffs=[str(x) for x in pq.all_coeffs()[::-1]],
                                      exact_identity=True))
            except Exception:
                relations.append(dict(k=k, minor=name,
                                      ratio_is_polynomial=False,
                                      ratio_sample=str(q)[:120]))
    exact = [r for r in relations if r.get('exact_identity')]
    return dict(tag=tag, n=nv, m=len(edges),
                detM=poly_coeffs(detM), DR=poly_coeffs(DR),
                A_diag=[poly_coeffs(A[(i, i)]) for i in range(3)],
                A_off=[poly_coeffs(A[(0, 1)]), poly_coeffs(A[(0, 2)]),
                       poly_coeffs(A[(1, 2)])],
                Tc=poly_coeffs(Tc),
                minors={k: poly_coeffs(v) for k, v in mins.items()},
                detA=poly_coeffs(detA),
                exact_relations=exact,
                n_exact=len(exact),
                sample_relations=relations[:6])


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
    title='R2199 terminal Schur-complement determinant certificate hunt',
    summary=dict(graphs=len(graphs),
                 graphs_with_exact_relation=sum(1 for g in graphs if g['n_exact']),
                 total_exact_relations=sum(g['n_exact'] for g in graphs)),
    verdict='if no exact relation exists, the (I+tL) adjugate/Schur route '
            'is a NO-GO for the 3-connected core and the equality multiplier '
            'must be sought elsewhere (e.g. the full weighted forest matrix)',
    graphs=graphs,
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1, default=str)
for g in graphs:
    print('  %-9s DR=%s Tc=%s exact=%d'
          % (g['tag'], g['DR'][:5], g['Tc'][:6], g['n_exact']))
    for r in g['exact_relations'][:3]:
        print('     k=%d minor=%s ratio=%s' % (r['k'], r['minor'],
                                               r['ratio_coeffs'][:8]))
print('JSON ->', OUT)
