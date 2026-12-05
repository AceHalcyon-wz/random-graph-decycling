# -*- coding: utf-8 -*-
"""R2155: T_c on the theta family Theta(a,b,c) with terminals on the three paths.

Computes the five class counts (Z_uv, Z_vw, Z_uw, Z_1, Z_5) by brute force over
edge subsets, then T_c = ab+ac+bc+c^2+cn-ne (R2136-A), and factors it with sympy.
Goal: detect a general closed form / product structure in (a,b,c).
"""
import sys
from itertools import combinations
import sympy as sp

sys.path.insert(0, '.')


def theta(a, b, c, off=(1, 1, 1)):
    """Vertices: s=0, t=1; P1 internal 2..a+1; P2 a+2..a+b+1; P3 a+b+2..a+b+c+1.
    off = (alpha,beta,gamma): distance from s of terminals u,v,w (>=1, <= path length-1?)."""
    E = []
    # P1: s -> ... -> t, a edges
    prev = 0
    for i in range(a):
        nxt = 1 if i == a - 1 else 2 + i
        E.append((prev, nxt))
        prev = nxt
    # P2, b edges
    prev = 0
    for i in range(b):
        nxt = 1 if i == b - 1 else a + 2 + i
        E.append((prev, nxt))
        prev = nxt
    # P3, c edges
    prev = 0
    for i in range(c):
        nxt = 1 if i == c - 1 else a + b + 2 + i
        E.append((prev, nxt))
        prev = nxt
    u = 2 + (off[0] - 1) if off[0] < a else 1
    v = a + 2 + (off[1] - 1) if off[1] < b else 1
    w = a + b + 2 + (off[2] - 1) if off[2] < c else 1
    n = a + b + c + 2
    return n, E, (u, v, w)


def counts(n, E, u, v, w):
    m = len(E)
    Z = [0] * (m + 1)
    C = {k: [0] * (m + 1) for k in ('uv', 'vw', 'uw', '1', '5')}
    for msk in range(1 << m):
        par = list(range(n))

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i in range(m):
            if msk >> i & 1:
                a0, b0 = E[i]
                ra, rb = f(a0), f(b0)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if not ok:
            continue
        sz = bin(msk).count('1')
        Z[sz] += 1
        roots = [f(x) for x in range(n)]
        x = roots[u] == roots[v]
        y = roots[v] == roots[w]
        z = roots[u] == roots[w]
        if x and y:
            C['5'][sz] += 1
        elif x:
            C['uv'][sz] += 1
        elif y:
            C['vw'][sz] += 1
        elif z:
            C['uw'][sz] += 1
        else:
            C['1'][sz] += 1
    return Z, C


def tc_poly(Z, C):
    t = sp.symbols('t')
    zp = lambda arr: sum(v * t ** i for i, v in enumerate(arr))
    a = zp(C['uv']); b = zp(C['vw']); c = zp(C['uw']); n1 = zp(C['1']); e5 = zp(C['5'])
    return sp.expand(a * b + a * c + b * c + c ** 2 + c * n1 - n1 * e5)


if __name__ == '__main__':
    t = sp.symbols('t')
    for (a, b, c) in [(2, 2, 2), (2, 2, 3), (2, 3, 3), (3, 3, 3), (2, 2, 4), (3, 3, 4), (4, 4, 4)]:
        n, E, tr = theta(a, b, c, (1, 1, 1))
        Z, C = counts(n, E, *tr)
        P = tc_poly(Z, C)
        print(f'theta({a},{b},{c}) off=(1,1,1) n={n}: deg={sp.degree(P, t)} lead={sp.LC(P, t)}')
        print('   factor:', sp.factor(P))
