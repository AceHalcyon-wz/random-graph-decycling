# -*- coding: utf-8 -*-
"""R2334-E: closed forms on the stars+U family.

Graph: terminals 0,1,2 ; non-terminals with stars to the terminals ;
U-edges among the non-terminals carry individual variables x_i (restricted to
exponent 0/1 here), star edges carry the uniform weight t.
Return T_c and its x-monomial slices.
"""
import sympy as sp
from collections import defaultdict

t = sp.symbols('t')
x, y = sp.symbols('x y')


def class_polys(edges, nv, u, v, w, nstar):
    """edges: list (a,b,is_U) ; variable = t for star edges, x_i for U edges.
    returns 5 sympy polys."""
    m = len(edges)
    acc = [sp.Integer(0)] * 5
    uid = -1
    ids = []
    for (a, b, isU) in edges:
        if isU:
            uid += 1
            ids.append(uid)
        else:
            ids.append(-1)
    acc = [defaultdict(int) for _ in range(5)]
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        mm, i = mask, 0
        while mm:
            if mm & 1:
                a, b = edges[i][0], edges[i][1]
                ra, rb = a, b
                while par[ra] != ra:
                    par[ra] = par[par[ra]]
                    ra = par[ra]
                while par[rb] != rb:
                    par[rb] = par[par[rb]]
                    rb = par[rb]
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            mm >>= 1
            i += 1
        if not ok:
            continue
        ns = 0
        ux = 0
        for i in range(m):
            if mask >> i & 1:
                if ids[i] >= 0:
                    ux += 1
                else:
                    ns += 1
        r = []
        for z in range(nv):
            q = z
            while par[q] != q:
                q = par[q]
            r.append(q)
        ru, rv, rw = r[u], r[v], r[w]
        k = 4 if ru == rv == rw else (1 if ru == rv else (2 if rv == rw else (3 if ru == rw else 0)))
        acc[k][(ns, ux)] += 1
    out = []
    for k in range(5):
        e = sp.Integer(0)
        for (ns, ux), c in acc[k].items():
            e += c * t**ns * (x**ux if ux else 1)
        out.append(sp.expand(e))
    return out


def Tc(polys):
    n, a, b, c, e = polys
    return sp.expand(a*b + a*c + b*c + c**2 + c*n - n*e)


def stars_path(mults):
    """3 non-terminals 3,4,5 with stars mults[i]=(m0,m1,m2); U = (3,4),(4,5).
    U-edges get exponent 0/1 -> use x for (3,4), y for (4,5) but only linear."""
    edges = []
    for i, (m0, m1, m2) in enumerate(mults):
        for _ in range(m0):
            edges.append((3 + i, 0, False))
        for _ in range(m1):
            edges.append((3 + i, 1, False))
        for _ in range(m2):
            edges.append((3 + i, 2, False))
    edges.append((3, 4, True))
    edges.append((4, 5, True))
    return edges


if __name__ == '__main__':
    for mults in [[(1, 1, 1)] * 3, [(2, 1, 1)] * 3, [(1, 1, 1), (2, 1, 1), (1, 1, 2)]]:
        E = stars_path(mults)
        P = class_polys(E, 6, 0, 1, 2, 0)
        T = Tc(P)
        print('mults', mults, ' len(T) terms', len(sp.Poly(T, t, x, y).terms()), flush=True)
        print('  T =', sp.factor(T), flush=True)
        cxy = sp.expand(T).coeff(x, 1).coeff(y, 1)
        print('  [xy]T =', sp.factor(cxy), ' all coeffs >=0:', all(
            c >= 0 for c in sp.Poly(cxy, t).all_coeffs()), flush=True)
        cx = sp.expand(T).coeff(x, 1).subs(y, 0)
        print('  [x]T(y=0) =', sp.factor(cx), ' nonneg:', all(
            c >= 0 for c in sp.Poly(cx, t).all_coeffs()), flush=True)
