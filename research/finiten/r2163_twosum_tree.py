# -*- coding: utf-8 -*-
"""R2163: 2-sum with a TREE side (terminals all on H1).  Exact class law (R2131-A).

For H = H1 ∪_{x,y} P_L (path of length L, no terminals):
  Z2 = (1+t)^L, X2 = t^L,  u = Z2 - X2,  v = X2/t = t^{L-1},
  Z_P(H) = (u - v) z_P(H1) + v z_P(H1 + xy).
Then T_c(H) = ab+ac+bc+c^2+cn-ne.  Check coefficientwise nonnegativity for L=1..5
on a battery of H1 (K4, theta, W4, C5, prism).  Also print the (u,v)-quadratic.
"""
import sys
from itertools import combinations
import sympy as sp

sys.path.insert(0, '.')


def classes(n, E, u, v, w):
    """exact class-count polynomials (list of int coeffs in t) by brute force."""
    m = len(E)
    Z = [0] * (m + 1)
    C = {k: [0] * (m + 1) for k in ('uv', 'vw', 'uw', '1', '5')}
    for msk in range(1 << m):
        par = list(range(n))

        def f(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        ok = True
        for i in range(m):
            if msk >> i & 1:
                a, b = E[i]
                ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if not ok:
            continue
        k = bin(msk).count('1')
        Z[k] += 1
        r = [f(x) for x in range(n)]
        x = r[u] == r[v]
        y = r[v] == r[w]
        z = r[u] == r[w]
        if x and y:
            C['5'][k] += 1
        elif x:
            C['uv'][k] += 1
        elif y:
            C['vw'][k] += 1
        elif z:
            C['uw'][k] += 1
        else:
            C['1'][k] += 1
    return Z, C


def zp(arr, t):
    return sum(c * t ** i for i, c in enumerate(arr))


def tc_from_classes(C, t):
    a = zp(C['uv'], t); b = zp(C['vw'], t); c = zp(C['uw'], t)
    n1 = zp(C['1'], t); e = zp(C['5'], t)
    return sp.expand(a * b + a * c + b * c + c ** 2 + c * n1 - n1 * e)


def twosum(n1_, E1, tr, x, y, L):
    t = sp.symbols('t')
    Z1, C1 = classes(n1_, E1, *tr)
    # H1 + xy (add edge if absent; if present, contraction irrelevant: +xy already there)
    E2 = list(E1)
    if (x, y) not in E2 and (y, x) not in E2:
        E2 = E2 + [(x, y)]
    Z1p, C1p = classes(n1_, E2, *tr)
    u = (1 + t) ** L - t ** L
    v = t ** (L - 1)
    counts = {}
    for key in ('uv', 'vw', 'uw', '1', '5'):
        z = zp(C1[key], t)
        zpi = zp(C1p[key], t)
        counts[key] = sp.expand((u - v) * z + v * zpi)
    a, b, c = counts['uv'], counts['vw'], counts['uw']
    nn, e = counts['1'], counts['5']
    T = sp.expand(a * b + a * c + b * c + c ** 2 + c * nn - nn * e)
    ok = all(co >= 0 for co in sp.Poly(T, t).all_coeffs())
    return ok, T


if __name__ == '__main__':
    t = sp.symbols('t')
    H1s = {
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2), (2, 3)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2), (2, 4)),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2), (2, 3)),
        'theta223': (9, None, (0, 1, 2), (2, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)],
                  (0, 1, 3), (2, 5)),
    }
    # theta(2,2,3) built explicitly
    n, E, tr = theta_fix = None, None, None
    aa, bb, cc = 2, 2, 3
    E = [(0, 3), (3, 1)]           # path1: s=0 - u=3 - t=1  (length 2)
    E += [(0, 4), (4, 1)]          # path2: s - v=4 - t
    E += [(0, 5), (5, 6), (6, 1)]  # path3: s - w=5 - 6 - t
    H1s['theta223'] = (7, E, (3, 4, 5), (5, 6))
    for nm, (n1_, E1, trk, xy) in H1s.items():
        res = []
        for L in (1, 2, 3, 4, 5):
            ok, T = twosum(n1_, E1, trk, xy[0], xy[1], L)
            res.append('L%d:%s' % (L, 'ok' if ok else 'NEG'))
        print(nm, ' '.join(res))
