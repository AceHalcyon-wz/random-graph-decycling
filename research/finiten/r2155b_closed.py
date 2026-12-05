# -*- coding: utf-8 -*-
"""R2155b: closed-form class counts for Theta(a,b,c) with terminals adjacent to s,
and symbolic T_c simplification.  Verifies the formula against brute force.
"""
import sys
import sympy as sp

sys.path.insert(0, '.')
from r2155_theta import theta, counts, tc_poly


def closed_counts(a, b, c):
    t = sp.symbols('t')
    p = 1 + t
    q = t
    N = a + b + c
    X = sp.expand(q ** 2 * p ** (N - 2) + q ** (a + b - 2) * p ** (c + 2))
    Y = sp.expand(q ** 2 * p ** (N - 2) + q ** (b + c - 2) * p ** (a + 2))
    W = sp.expand(q ** 2 * p ** (N - 2) + q ** (a + c - 2) * p ** (b + 2))
    E = sp.expand(q ** 3 * p ** (N - 3) + q ** (N - 3) * p ** 3)
    Z = sp.expand(p ** N - q ** (a + b) * p ** c - q ** (a + c) * p ** b
                  - q ** (b + c) * p ** a + 2 * q ** N)
    n = sp.expand(Z - X - Y - W + 2 * E)
    return X, Y, W, E, Z, n


def check(a, b, c):
    n, E, tr = theta(a, b, c, (1, 1, 1))
    Zb, Cb = counts(n, E, *tr)
    t = sp.symbols('t')
    zp = lambda arr: sum(v * t ** i for i, v in enumerate(arr))
    bf = {'uv': zp(Cb['uv']), 'vw': zp(Cb['vw']), 'uw': zp(Cb['uw']),
          '1': zp(Cb['1']), '5': zp(Cb['5'])}
    X, Y, W, E5, Z, n1 = closed_counts(a, b, c)
    ok = (sp.expand(bf['uv'] - X) == 0 and sp.expand(bf['vw'] - Y) == 0
          and sp.expand(bf['uw'] - W) == 0 and sp.expand(bf['5'] - E5) == 0
          and sp.expand(bf['1'] - n1) == 0)
    Tc = sp.expand(X * Y + X * W + Y * W + W ** 2 + W * n1 - n1 * E5)
    return ok, Tc


if __name__ == '__main__':
    t = sp.symbols('t')
    for abc in [(2, 2, 2), (2, 2, 3), (2, 3, 3), (3, 3, 3), (2, 2, 4), (3, 3, 4)]:
        ok, Tc = check(*abc)
        print(abc, 'closed-form match:', ok, '| T_c coeffs nonneg:',
              all(c >= 0 for c in sp.Poly(Tc, t).all_coeffs()), '| deg', sp.degree(Tc, t))
        if abc == (2, 2, 3):
            print('   Tc =', sp.factor(Tc))
