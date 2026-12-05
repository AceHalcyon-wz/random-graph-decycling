# -*- coding: utf-8 -*-
"""R2166-A (iv) check: top shell of T_c(H) equals tau(G)^2 * u_e(f)^2.

G connected, e=uv, f=vw distinct non-bridge edges, H = G - {e,f}.
T_c(H) computed by brute force class enumeration; its highest nonzero shell
should be t^(2n-4) (n=|V(G)|) and equal tau(G)^2 * u_e(f)^2 where
u_e(f) = b_f^T L^+ b_e (transfer current, Moore-Penrose pseudoinverse).
"""
import sys, itertools
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, tc_from_classes

t = sp.symbols('t')


def tau_g(n, E):
    L = sp.zeros(n, n)
    for (a, b) in E:
        L[a, a] += 1
        L[b, b] += 1
        L[a, b] -= 1
        L[b, a] -= 1
    M = L[:-1, :-1]
    return sp.Integer(M.det())


def uef(n, E, e, f):
    L = sp.zeros(n, n)
    for (a, b) in E:
        L[a, a] += 1
        L[b, b] += 1
        L[a, b] -= 1
        L[b, a] -= 1
    Lp = L.pinv()
    def bvec(x):
        v = sp.zeros(n, 1)
        v[x[0]] = 1
        v[x[1]] = -1
        return v
    be = bvec(e); bf = bvec(f)
    return sp.nsimplify(sp.expand((bf.T * Lp * be)[0, 0]))


def run(name, n, E):
    print('=== ', name, 'n=%d m=%d tau=%s' % (n, len(E), tau_g(n, E)))
    for e, f in itertools.combinations(E, 2):
        shared = len(set(e) & set(f))
        if shared != 1:
            continue
        # non-bridge check: edge in a cycle <=> tau(G-e) != 0
        if tau_g(n, [g for g in E if g != e]) == 0 or tau_g(n, [g for g in E if g != f]) == 0:
            continue
        H = [g for g in E if g != e and g != f]
        # terminals: endpoints of e,f with the common vertex as middle
        a = [x for x in e if x not in f]
        c = [x for x in f if x not in e]
        if not a or not c:
            continue
        u, w = a[0], c[0]
        v = [x for x in e if x in f][0]
        tr = (u, v, w)
        Zc, C = classes(n, H, *tr)
        Tc = sp.expand(tc_from_classes(C, t))
        P = sp.Poly(Tc, t)
        cs = P.all_coeffs()[::-1]
        top = max(i for i, c in enumerate(cs) if c != 0) if any(c != 0 for c in cs) else None
        tau = tau_g(n, E)
        u = uef(n, E, e, f)
        pred = sp.expand(tau ** 2 * u ** 2)
        print(' e=%s f=%s tr=%s topdeg=%s (2n-4=%d) topcoef=%s pred=%s match=%s' % (
            e, f, tr, top, 2 * n - 4, cs[top] if top is not None else None, pred,
            (top is not None and top == 2 * n - 4 and sp.simplify(cs[top] - pred) == 0)))


if __name__ == '__main__':
    run('K4', 4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    run('W4', 5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)])
    run('C5', 5, [(i, (i + 1) % 5) for i in range(5)])
    run('K33', 6, [(i, 3 + j) for i in range(3) for j in range(3)])
    run('prism', 6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)])
    run('theta222', 5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)])
