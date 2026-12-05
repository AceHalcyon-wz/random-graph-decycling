# -*- coding: utf-8 -*-
"""R2369 gates.

G1  identity  T_all(G;u,y) := sum_F u^|F| y^{c_all(F)} prod_C |C|
              = det(y I + u L_G)          (c_all = components of (V,F), isolated included)
     checked symbolically incl. one multigraph.
G2  tax telescoping: with Lambda(alpha,r) = (1/n) log R_G^{(alpha)}(r),
        R^{(1)}(r) = det(I + r L_G),  R^{(0)}(r) = Z_G(r) = sum_F r^|F|,
     the vertex->edge gauge tax plus the rooting tax telescope exactly:
        log u + Lambda(1,1) - Lambda(1,u)   (gauge, exact eigenvalue form)
      + Lambda(1,u) - Lambda(0,u)          (rooting, = -sigma at weight u)
      = log u + Lambda(1,1) - Lambda(0,u)  (total), cross term 0.
G3  U-expansion fiber matrix M_{ST}=(B(v_S,v_T)+B(v_T,v_S))/2 is NOT PSD:
     explicit negative leading 3x3 minor (kills the Gram carrier for Cross(U,e)).
"""
import io
import json
import os
import sys
from fractions import Fraction

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def comps_all(n, edges):
    p = list(range(n))

    def f(x):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x
    for a, b in edges:
        ra, rb = f(a), f(b)
        if ra != rb:
            p[rb] = ra
    g = {}
    for v in range(n):
        g.setdefault(f(v), set()).add(v)
    return list(g.values())


def forest_list(n, edges):
    m = len(edges)
    for mask in range(1 << m):
        es = [edges[i] for i in range(m) if (mask >> i) & 1]
        p = list(range(n))

        def f(x):
            while p[x] != x:
                p[x] = p[p[x]]
                x = p[x]
            return x
        ok = True
        for a, b in es:
            ra, rb = f(a), f(b)
            if ra == rb:
                ok = False
                break
            p[rb] = ra
        if ok:
            yield es


def T_all(n, edges, u, y):
    tot = sp.Integer(0)
    for es in forest_list(n, edges):
        cs = comps_all(n, es)
        w = u ** len(es) * y ** len(cs)
        for c in cs:
            w *= len(c)
        tot += w
    return sp.expand(tot)


def Z_forest(n, edges, r):
    tot = sp.Integer(0)
    for es in forest_list(n, edges):
        tot += r ** len(es)
    return sp.expand(tot)


def R_rooted(n, edges, r):
    """R^{(1)} = det(I + r L)."""
    L = sp.zeros(n)
    for a, b in edges:
        L[a, a] += 1
        L[b, b] += 1
        L[a, b] -= 1
        L[b, a] -= 1
    return sp.expand((sp.eye(n) + r * L).det())


def lap_eigs(n, edges):
    L = sp.zeros(n)
    for a, b in edges:
        L[a, a] += 1
        L[b, b] += 1
        L[a, b] -= 1
        L[b, a] -= 1
    return sorted([sp.simplify(e) for e in L.eigenvals().keys() for _ in range(L.eigenvals()[e])])


def graph_cases():
    return {
        'K3': (3, [(0, 1), (1, 2), (0, 2)]),
        'P4': (4, [(0, 1), (1, 2), (2, 3)]),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        'K4': (4, [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]),
        'theta222': (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
        'K33': (6, [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5)]),
        'multiedge': (3, [(0, 1), (0, 1), (1, 2), (0, 2)]),
    }


def gate_identity():
    u, y = sp.symbols('u y')
    out = {}
    for name, (n, E) in graph_cases().items():
        T = T_all(n, E, u, y)
        # build Laplacian properly
        L = sp.zeros(n)
        for a, b in E:
            L[a, a] += 1
            L[b, b] += 1
            L[a, b] -= 1
            L[b, a] -= 1
        D = sp.expand((y * sp.eye(n) + u * L).det())
        out[name] = dict(n=n, m=len(E), residual=str(sp.expand(T - D)),
                         y1_slice_residual=str(sp.expand(T.subs(y, 1) - (sp.eye(n) + u * L).det())))
    return out


def gate_tax():
    u = sp.symbols('u', positive=True)
    out = {}
    for name, (n, E) in graph_cases().items():
        if n > 5:
            continue
        T1 = T_all(n, E, u, 1)          # Lambda(1,u) * n
        Tu = T_all(n, E, u, u)          # (log u)*n + Lambda(1,1)*n
        lam = lap_eigs(n, E)
        gauge_formula = sp.log(Tu) - sp.log(T1) - (n * sp.log(u)) - \
            sum(sp.log(1 + l) - sp.log(1 + u * l) for l in lam)
        zero_check = sp.simplify(sp.exp(sp.expand(gauge_formula)) - 1)
        out[name] = dict(gauge_residual_exp_minus_1=str(zero_check),
                         nu=str([str(l) for l in lam]))
    return out


def gate_psd():
    """explicit negative leading 3x3 minor of the U-expansion fiber matrix."""
    import u_gram_psd as g
    t = Fraction(1)
    res = {}
    for name, (nv, E, U) in {
        'B_path2': (6, [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (1, 4), (2, 4), (2, 5), (0, 5), (3, 4), (4, 5)],
                    [(3, 4), (4, 5)]),
        'A_single': (6, [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (1, 4), (2, 4), (2, 5), (0, 5), (3, 4)],
                     [(3, 4)]),
    }.items():
        Hs = g.build_Hs(nv, E, U)
        vs = [g.class_polys(ns, es, g.TERM) for (_, _, ns, es) in Hs]
        k = len(vs)
        M = [[(g.B(g.label_eval(vs[i], t), g.label_eval(vs[j], t)) +
               g.B(g.label_eval(vs[j], t), g.label_eval(vs[i], t))) / 2 for j in range(k)] for i in range(k)]
        dets = []
        for j in range(k):
            sub = [[M[i][l] for l in range(j + 1)] for i in range(j + 1)]
            dets.append(g.det_frac(sub))
        # explicit rational witness for the first negative minor (size 3)
        wit = None
        import numpy as np
        for j in range(k):
            if dets[j] < 0:
                sz = j + 1
                sub = [[M[i][l] for l in range(sz)] for i in range(sz)]
                A = np.array([[float(sub[i][l]) for l in range(sz)] for i in range(sz)])
                w, V = np.linalg.eigh(A)
                vec = [Fraction(float(x)).limit_denominator(2000) for x in V[:, 0]]
                q = sum(vec[i] * sub[i][l] * vec[l] for i in range(sz) for l in range(sz))
                if q > 0:                      # pick the most negative eigvec direction
                    vec = [Fraction(float(x)).limit_denominator(2000) for x in V[:, -1]]
                    q = sum(vec[i] * sub[i][l] * vec[l] for i in range(sz) for l in range(sz))
                wit = dict(size=sz, det=str(dets[j]), eig=float(w[0]),
                           vector=[str(x) for x in vec], value=str(q))
                break
        res[name] = dict(k=k, leading_dets=[str(d) for d in dets], witness=wit,
                         PSD=all(d >= 0 for d in dets))
    return res


def main():
    out = dict(G1_identity=gate_identity(), G2_tax=gate_tax(), G3_psd=gate_psd())
    print(json.dumps(out, indent=1))
    base = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    path = os.path.join(base, 'decycling_results', 'finiten', 'r2369_tau_identity_tax_psd.json')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with io.open(path, 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
    print('written', path)


if __name__ == '__main__':
    main()
