"""R2047: test  Phi = B_uw * Z_uw  for uw-leaf-only uw-sides (parallel length-2 paths between u,w).

H = one uv-leaf (for the squares) + one vw-leaf + k uw-leaves.  Compute Phi = T / squares.
Uw-side graph: vertices u=0, w=1, leaves 2.. ; edges (0, leaf), (1, leaf).
Compare Phi with B*Z where Z = #forests (weighted) and B = weighted #forests connecting u,w.
"""
import sys, itertools
from collections import defaultdict
sys.path.insert(0, '.')
import sympy as sp
from fac_2044 import five_counts


def T_and_Phi(k):
    # vertices: u=0, v=1, w=2 ; uv-leaf 3 ; vw-leaf 4 ; uw-leaves 5..5+k-1
    E = [(0, 3), (1, 3), (1, 4), (2, 4)]
    for j in range(k):
        E += [(0, 5 + j), (2, 5 + j)]
    n = 5 + k
    cnt, x = five_counts(n, E)
    Z = sum(cnt[t] for t in ['1', 'uv', 'uw', 'vw', '5'])
    T = sp.expand(cnt['uv'] * cnt['vw'] + cnt['uw'] * (Z - cnt['5']) - cnt['5'] * cnt['1'])
    fac = (1 + x[0] + x[1]) ** 2 * (1 + x[2] + x[3]) ** 2
    quo, r = sp.div(T, fac, *x)
    return sp.expand(quo), r, x, E


def BZ(k):
    # uw-side: u=0, w=1, leaves 2..k+1 ; edges (0,leaf),(1,leaf)
    m = 2 * k
    xs = sp.symbols('t0:%d' % m)
    Zt = sp.Integer(0)
    B = sp.Integer(0)
    for mask in range(1 << m):
        par = list(range(2 + k))
        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        ok = True
        for i in range(k):
            e1, e2 = 2 * i, 2 * i + 1
            for (j, e) in ((0, e1), (1, e2)):
                if (mask >> e) & 1:
                    ra, rb = find(0), find(2 + i)
                    if ra == rb:
                        ok = False
                        break
                    par[ra] = rb
            if not ok:
                break
        if not ok:
            continue
        # check acyclicity fully
        par = list(range(2 + k))
        def find2(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        ok = True
        for i in range(k):
            for (a, b, e) in ((0, 2 + i, 2 * i), (1, 2 + i, 2 * i + 1)):
                if (mask >> e) & 1:
                    ra, rb = find2(a), find2(b)
                    if ra == rb:
                        ok = False
                        break
                    par[ra] = rb
            if not ok:
                break
        if not ok:
            continue
        wt = sp.Integer(1)
        for e in range(m):
            if (mask >> e) & 1:
                wt *= xs[e]
        Zt += wt
        if find2(0) == find2(1):
            B += wt
    return Zt, B, xs


for k in (1, 2, 3):
    Phi, r, x, E = T_and_Phi(k)
    Zt, B, xs = BZ(k)
    # map uw-leaf edge weights: in H, uw-leaf j has edges (0,5+j) and (2,5+j) -> x[4+2j? ]
    # find indices
    idx = []
    for j in range(k):
        i1 = E.index((0, 5 + j))
        i2 = E.index((2, 5 + j))
        idx.append((i1, i2))
    sub = {xs[2 * j]: x[idx[j][0]] for j in range(k)}
    sub.update({xs[2 * j + 1]: x[idx[j][1]] for j in range(k)})
    pred = sp.expand(B * Zt).subs(sub, simultaneous=True)
    print('k=%d: rem=%s  Phi==B*Z: %s  #terms Phi=%d, B*Z=%d' %
          (k, sp.simplify(r) == 0, sp.expand(Phi - pred) == 0,
           len(sp.Poly(Phi, *x).terms()) if Phi != 0 else 0,
           len(sp.Poly(pred, *x).terms()) if pred != 0 else 0), flush=True)
