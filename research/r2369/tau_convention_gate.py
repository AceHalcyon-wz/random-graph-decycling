# -*- coding: utf-8 -*-
"""R2369 gate: which bi-graded convention does T_G(u,y) use?

Two candidates:
  T_all(G) = sum_F u^{|F|} y^{c_all(F)} prod_C |C|   (c_all = components of (V,F), isolated included)
  T_cov(G) = sum_F u^{|F|} y^{c_cov(F)} prod_C |C|   (c_cov = components with >=1 edge)

Known identity to check:  T_all(G) = det(y*I + u*L_G) = y^n det(I + (u/y) L_G).

Also compare R2368-A closed form  y(Nu+y)((N+2)u+y)(2u+y)^{N-1}  (Theta_N, N s-t paths of length 2)
against both conventions, and R2366-A(iii) K_3 value 1+6uy+9u^2 y .
"""
import itertools
import json
import os
import sympy as sp


def comps(n, edges):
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


def forests(n, edges):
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


def T_both(n, edges, u, y):
    ta = sp.Integer(0)
    tc = sp.Integer(0)
    for es in forests(n, edges):
        cc = comps(n, es)
        size = sp.Integer(1)
        for C in cc:
            size *= len(C)
        ca = len(cc)
        ccv = sum(1 for C in cc if len(C) >= 2)
        ta += u ** len(es) * y ** ca * size
        tc += u ** len(es) * y ** ccv * size
    return sp.expand(ta), sp.expand(tc)


def laplacian_det(n, edges, u, y):
    L = sp.zeros(n)
    for a, b in edges:
        L[a, a] += 1
        L[b, b] += 1
        L[a, b] -= 1
        L[b, a] -= 1
    return sp.expand((y * sp.eye(n) + u * L).det())


def theta_edges(N):
    es = []
    for i in range(N):
        v = 2 + i
        es += [(0, v), (v, 1)]
    return N + 2, es


def main():
    u, y = sp.symbols("u y")
    out = {}

    # K3
    n, E = 3, [(0, 1), (1, 2), (0, 2)]
    ta, tc = T_both(n, E, u, y)
    out['K3'] = dict(T_all=str(ta), T_cov=str(tc), det_identity=str(sp.simplify(ta - laplacian_det(n, E, u, y))),
                     doc_quote='1+6*u*y+9*u**2*y')

    # Theta_N
    fans = {}
    for N in range(1, 5):
        n, E = theta_edges(N)
        ta, tc = T_both(n, E, u, y)
        form = sp.expand(y * (N * u + y) * ((N + 2) * u + y) * (2 * u + y) ** (N - 1))
        fans[N] = dict(T_all=str(ta), T_cov=str(tc),
                       closed_form=str(form),
                       match_all=bool(sp.simplify(ta - form) == 0),
                       match_cov=bool(sp.simplify(tc - form) == 0),
                       det_identity=bool(sp.simplify(ta - laplacian_det(n, E, u, y)) == 0))
    out['Theta_N'] = fans

    # a few more graphs: det identity
    tests = {
        'P3': (3, [(0, 1), (1, 2)]),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
        'diamond': (4, [(0, 1), (1, 2), (0, 2), (0, 3), (3, 2)]),
        'K4': (4, [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]),
        'theta222': (5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]),
    }
    ident = {}
    for name, (n, E) in tests.items():
        ta, tc = T_both(n, E, u, y)
        ident[name] = dict(det_residual=str(sp.expand(ta - laplacian_det(n, E, u, y)),
                                            ), T_all=str(ta), T_cov=str(tc))
    out['det_identity'] = ident
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
