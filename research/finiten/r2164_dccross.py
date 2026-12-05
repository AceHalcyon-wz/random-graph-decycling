# -*- coding: utf-8 -*-
"""R2164: deletion-contraction vector identity + DC-cross inequality (T_c induction).

For an edge e=xy of H with at most one terminal endpoint:
  z(H) = z(H-e) + t z(H/e)   (coordinatewise polynomial identity),
  Q(z(H)) = Q(z(H-e)) + 2t B(z(H-e), z(H/e)) + t^2 Q(z(H/e)).
Hence T_c >= 0 on H follows from T_c >= 0 on H-e and H/e plus the cross term
  DC-cross: B(z(H-e), z(H/e)) >= 0 (coefficientwise).
Base: graphs whose every edge joins two terminals (<= 3 edge types).
"""
import sys, random
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp

t = sp.symbols('t')


def vec(n, E, tr):
    Z, C = classes(n, E, *tr)
    return (zp(C['uv'], t), zp(C['vw'], t), zp(C['uw'], t), zp(C['1'], t), zp(C['5'], t))


def contract(n, E, x, y):
    lab = {}
    idx = 0
    for v in range(n):
        if v == y:
            continue
        lab[v] = idx
        idx += 1
    E2 = []
    for (a, b) in E:
        a = x if a == y else a
        b = x if b == y else b
        if a != b:
            E2.append((lab[a], lab[b]))
    return n - 1, E2, lab


def Q(v):
    a, b, c, n, e = v
    return sp.expand(a * b + a * c + b * c + c * c + c * n - n * e)


def Bpol(x, y):
    return sp.expand((Q(tuple(x[i] + y[i] for i in range(5))) - Q(x) - Q(y)) / 2)


def nonneg(p):
    return all(c >= 0 for c in sp.Poly(sp.expand(p), t).all_coeffs())


def base_three_vertex(p, q, r):
    """T_c for the 3-terminal multigraph with p,q,r parallel edges on uv,vw,uw."""
    a, b, c, n, e = sp.symbols('a b c n e')
    # enumerate forests by which edge type is present (at most one per type)
    Z1 = sp.Integer(1) + p * t + q * t + r * t + p * q * t**2 + p * r * t**2 + q * r * t**2
    # class counts: uv-class = only uv present, or uv+? must keep v separated from w
    Z_uv = p * t * (1 + r * t)          # uv present, vw absent (uw optional)
    Z_vw = q * t * (1 + r * t)
    Z_uw = r * t * (1 + q * t)          # uw present, vw absent: v separated
    Z1c = sp.Integer(1) + p * t + q * t + r * t   # exactly one type present -> class 1
    Z5 = p * q * t**2 + p * r * t**2 + q * r * t**2 + p * q * r * t**3  # three? no cycle
    # class 5 requires all three connected: two types with a common terminal (path)
    Z5 = p * q * t**2 + p * r * t**2 + q * r * t**2
    Tc = sp.expand(Z_uv * Z_vw + Z_uv * Z_uw + Z_vw * Z_uw + Z_uw**2 + Z_uw * Z1c - Z1c * Z5)
    return sp.expand(Tc)


if __name__ == '__main__':
    # (a) vector identity
    rng = random.Random(20261113)
    idok = 0; idbad = 0
    for trial in range(60):
        n = rng.randint(5, 8)
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(pairs)
        E = pairs[:rng.randint(n - 1, min(len(pairs), n + 3))]
        tr = tuple(rng.sample(range(n), 3))
        e = rng.choice(E)
        if sum(1 for q in tr if q in e) > 1:
            continue
        n2, E2, lab = contract(n, E, e[0], e[1])
        tr2 = tuple(lab[(e[0] if q == e[1] else q)] for q in tr)
        E1 = [f for f in E if f != e]
        z = vec(n, E, tr); zm = vec(n, E1, tr); zc = vec(n2, E2, tr2)
        ok = all(sp.expand(z[i] - zm[i] - t * zc[i]) == 0 for i in range(5))
        idok += 1 if ok else 0
        idbad += 0 if ok else 1
        # (b) DC-cross
        p = Bpol(zm, zc)
        if not nonneg(p):
            print('DC-cross NEG', n, E, tr, e)
    print('vector identity ok/bad:', idok, idbad)
    # (c) base case
    Tc = base_three_vertex(sp.symbols('p'), sp.symbols('q'), sp.symbols('r'))
    print('base Tc =', Tc)
