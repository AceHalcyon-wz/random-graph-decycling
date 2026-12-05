# -*- coding: utf-8 -*-
"""R2198 -- hunt for a DETERMINANT (matrix-forest / Desnanot-Jacobi) certificate
for T_c, aimed at the 3-connected core (R2190-A review's upgrade path).

Matrix-forest theorem (Chebotarev-Shamis): for M = I + t*L_H (weighted
Laplacian), adj(M)_{ij} and det(M) are generating functions of rooted forests.
If T_c can be written as a 2x2 minor of adj(M) (or a Jacobi combination),
then positive semidefiniteness of M^{-1} gives T_c >= 0 WITH an explicit
determinantal certificate that works for EVERY graph, including 3-connected
ones.  This is exactly a Putinar/Schur-complement equality multiplier of the
kind R1857-A used for the top shell.

Exact symbolic test on small graphs: compute
  * class-count polynomials Z_P(H) (5 classes of terminal partitions),
  * T_c = (N+B+C)(N+A+C) - N(N+A+B+C+E),
  * det M, and all adj(M) principal/off-diagonal minors,
  * Jacobi identity  adj_uu*adj_vv - adj_uv^2 = det(M)*det(M_hat{u,v}),
and SEARCH for an exact polynomial identity between T_c and these minors
(with a positive cofactor).  All arithmetic exact (sympy, integer/F rationals).

Output: decycling_results/finiten/r2198_jacobi.json
"""
import io
import itertools
import json
import os

import sympy as sp

t = sp.symbols('t', nonnegative=True)
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten', 'r2198_jacobi.json')


def class_counts(nv, edges, u=0, v=1, w=2):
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
        ru, rv, rw = find(u), find(v), find(w)
        cl = ('e' if ru == rv == rw else 'a' if ru == rv else
              'b' if rv == rw else 'c' if ru == rw else 'n')
        out[cl] += wt
    return {k: sp.Poly(sp.expand(val.subs({s: t for s in zs})), t).as_expr()
            for k, val in out.items()}


def minor(M, drop_rows, drop_cols):
    keep_r = [i for i in range(M.rows) if i not in drop_rows]
    keep_c = [j for j in range(M.cols) if j not in drop_cols]
    sub = M.extract(keep_r, keep_c)
    return sp.expand(sub.det(method='berkowitz'))


def analyse(nv, edges, tag):
    # weighted Laplacian with edge weight t
    M = sp.eye(nv)
    for (i, j) in edges:
        M[i, i] += t
        M[j, j] += t
        M[i, j] -= t
        M[j, i] -= t
    detM = sp.expand(M.det(method='berkowitz'))
    adj = {}
    for i in range(nv):
        for j in range(nv):
            if i <= j and i < 3 and j < 3:
                sgn = (-1) ** (i + j)
                adj[(i, j)] = sp.expand(sgn * minor(M, [j], [i]))
    cc = class_counts(nv, edges)
    N, A, B, C, E = (cc[k] for k in 'nabce')
    Z = N + A + B + C + E
    Tc = sp.expand((N + B + C) * (N + A + C) - N * Z)
    Zuv = N + B + C
    Zvw = N + A + C
    # Jacobi identity with u=0,v=1
    jac_lhs = sp.expand(adj[(0, 0)] * adj[(1, 1)] - adj[(0, 1)] ** 2)
    jac_rhs = sp.expand(detM * minor(M, [0, 1], [0, 1]))
    jac_ok = sp.expand(jac_lhs - jac_rhs) == 0
    # search exact relations: is Tc a rational multiple of jac_lhs?
    ratio = sp.cancel(sp.together(Tc / jac_lhs)) if jac_lhs != 0 else None
    ratio_is_polynomial = False
    try:
        rp = sp.Poly(sp.cancel(Tc / jac_lhs), t)
        ratio_is_polynomial = True
        ratio_coeffs = [str(x) for x in rp.all_coeffs()[::-1]]
    except Exception:
        ratio_coeffs = None
    return dict(tag=tag, n=nv, m=len(edges),
                detM_coeffs=[int(x) for x in sp.Poly(detM, t).all_coeffs()[::-1]],
                adj00=[int(x) for x in sp.Poly(adj[(0, 0)], t).all_coeffs()[::-1]],
                adj11=[int(x) for x in sp.Poly(adj[(1, 1)], t).all_coeffs()[::-1]],
                adj01=[int(x) for x in sp.Poly(adj[(0, 1)], t).all_coeffs()[::-1]],
                Zuv=[int(x) for x in sp.Poly(Zuv, t).all_coeffs()[::-1]],
                Zvw=[int(x) for x in sp.Poly(Zvw, t).all_coeffs()[::-1]],
                Z1=[int(x) for x in sp.Poly(N, t).all_coeffs()[::-1]],
                Tc=[int(x) for x in sp.Poly(Tc, t).all_coeffs()[::-1]],
                jacobi_identity=jac_ok,
                Tc_over_jac_is_polynomial=ratio_is_polynomial,
                ratio_coeffs=ratio_coeffs,
                Tc_nonneg=all(x >= 0 for x in sp.Poly(Tc, t).all_coeffs()))


graphs = []
for name, nv, E in [
    ('K4', 4, list(itertools.combinations(range(4), 2))),
    ('diamond', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]),
    ('C4', 4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    ('K33', 6, [(i, j) for i in range(3) for j in range(3, 6)]),
    ('W4', 5, [(0, 1), (1, 2), (2, 3), (3, 0)]
     + [(4, i) for i in range(4)]),
    ('K5', 5, list(itertools.combinations(range(5), 2))),
    ('theta223', 6, [(0, 2), (2, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1)]),
]:
    graphs.append(analyse(nv, E, name))

payload = dict(
    title='R2198 determinant/matrix-forest certificate hunt for T_c',
    aim='a Desnanot-Jacobi identity for T_c would give Kahn k=2 on '
        '3-connected cores via positive definiteness of (I+tL)^{-1}',
    graphs=graphs,
    summary=dict(graphs=len(graphs),
                 jacobi_identities=sum(1 for g in graphs if g['jacobi_identity']),
                 Tc_over_jac_polynomial=sum(1 for g in graphs
                                            if g['Tc_over_jac_is_polynomial']),
                 Tc_all_nonneg=all(g['Tc_nonneg'] for g in graphs)),
)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8', newline='') as fh:
    json.dump(payload, fh, ensure_ascii=False, indent=1, default=str)
for g in graphs:
    print('  %-10s detM=%s adj00=%s Tc=%s jac=%s ratio_poly=%s'
          % (g['tag'], g['detM_coeffs'][:6], g['adj00'][:5], g['Tc'][:6],
             g['jacobi_identity'], g['Tc_over_jac_is_polynomial']))
    if g['ratio_coeffs']:
        print('       ratio coeffs', g['ratio_coeffs'][:8])
print('JSON ->', OUT)
