# -*- coding: utf-8 -*-
"""R2334-A gate: the smallest non-star block ("shrub") and the defect
Delta_f = W_f - eps_f (g_f - 1)  with W_f = alpha beta + alpha gamma + beta gamma.
Exact integer polynomial arithmetic, full 2^m enumeration of forests.
"""
import json
import sympy as sp

t = sp.symbols('t')
EDGES = [('x', 0), ('x', 1), ('y', 1), ('y', 2), ('x', 'y')]
NV = ['x', 'y', 0, 1, 2]


def _find(par, a):
    while par[a] != a:
        par[a] = par[par[a]]
        a = par[a]
    return a


def enumerate_forests():
    out = []
    m = len(EDGES)
    for mask in range(1 << m):
        par = {v: v for v in NV}
        ok = True
        for i, (a, b) in enumerate(EDGES):
            if mask >> i & 1:
                ra, rb = _find(par, a), _find(par, b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if not ok:
            continue
        par = {v: v for v in NV}
        for i, (a, b) in enumerate(EDGES):
            if mask >> i & 1:
                ra, rb = _find(par, a), _find(par, b)
                if ra != rb:
                    par[ra] = rb
        r = {j: _find(par, j) for j in (0, 1, 2)}
        if r[0] == r[1] == r[2]:
            cl = 'e'
        elif r[0] == r[1]:
            cl = 'a'
        elif r[1] == r[2]:
            cl = 'b'
        elif r[0] == r[2]:
            cl = 'c'
        else:
            cl = 'n'
        out.append((cl, bin(mask).count('1')))
    return out


def main():
    F = enumerate_forests()
    g = sum(t ** d for _, d in F)
    n_ = sum(t ** d for cl, d in F if cl == 'n')
    a_ = sum(t ** d for cl, d in F if cl == 'a')
    b_ = sum(t ** d for cl, d in F if cl == 'b')
    c_ = sum(t ** d for cl, d in F if cl == 'c')
    e_ = sum(t ** d for cl, d in F if cl == 'e')
    W = sp.expand(a_ * b_ + a_ * c_ + b_ * c_)
    Delta = sp.expand(W - e_ * (g - 1))
    H4 = sp.expand(g * c_ - e_)
    rep = {'g': str(sp.expand(g)), 'n': str(sp.expand(n_)), 'a': str(sp.expand(a_)),
           'b': str(sp.expand(b_)), 'c': str(sp.expand(c_)), 'e': str(sp.expand(e_)),
           'W': str(W), 'eps(g-1)': str(sp.expand(e_ * (g - 1))), 'Delta': str(Delta),
           'H4': str(H4),
           'Delta_all_nonneg': all(c >= 0 for c in sp.Poly(Delta, t).all_coeffs()),
           'H4_all_nonneg': all(c >= 0 for c in sp.Poly(H4, t).all_coeffs())}
    for k, v in rep.items():
        print(k, '=', v)
    with open(r'D://Users//15272//Desktop//AI4MATH//research//r2334//shrub_delta.json', 'w') as f:
        json.dump(rep, f, indent=1)


if __name__ == '__main__':
    main()
