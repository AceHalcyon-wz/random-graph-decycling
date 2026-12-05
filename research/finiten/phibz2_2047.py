"""R2047b: clean test of  Phi =? B_uw * Z_uw  on parallel uw-path families.
H = uv-leaf + vw-leaf + k uw-leaves (u=0,v=1,w=2; uv-leaf 3; vw-leaf 4; uw-leaves 5..).
Uw-side graph: u=0,w=1, leaves 2..k+1, edges (0,leaf),(1,leaf).
"""
import sys
import sympy as sp
sys.path.insert(0, '.')
from fac_2044 import five_counts


def acyclic_conn(n, E, mask):
    par = list(range(n))
    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for i, (a, b) in enumerate(E):
        if (mask >> i) & 1:
            ra, rb = find(a), find(b)
            if ra == rb:
                return None
            par[ra] = rb
    return find(0) == find(1)


def BZ(k):
    m = 2 * k
    xs = sp.symbols('t0:%d' % m)
    E = []
    for j in range(k):
        E.append((0, 2 + j))
        E.append((1, 2 + j))
    Z = sp.Integer(0)
    B = sp.Integer(0)
    for mask in range(1 << m):
        c = acyclic_conn(2 + k, E, mask)
        if c is None:
            continue
        wt = sp.Integer(1)
        for i in range(m):
            if (mask >> i) & 1:
                wt *= xs[i]
        Z += wt
        if c:
            B += wt
    return Z, B, xs


def T_Phi(k):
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


for k in (1, 2, 3):
    Phi, r, x, E = T_Phi(k)
    Z, B, xs = BZ(k)
    sub = {}
    for j in range(k):
        sub[xs[2 * j]] = x[E.index((0, 5 + j))]
        sub[xs[2 * j + 1]] = x[E.index((2, 5 + j))]
    pred = sp.expand(B * Z).subs(sub, simultaneous=True)
    print('k=%d rem0=%s  Phi==B*Z: %s | #Phi=%d #BZ=%d  #Z=%d #B=%d' %
          (k, r == 0, sp.expand(Phi - pred) == 0,
           len(sp.Poly(Phi, *x).terms()) if Phi != 0 else 0,
           len(sp.Poly(pred, *x).terms()) if pred != 0 else 0,
           len(sp.Poly(Z, *xs).terms()) if Z != 0 else 0,
           len(sp.Poly(B, *xs).terms()) if B != 0 else 0), flush=True)
    if sp.expand(Phi - pred) != 0:
        print('   Phi =', sp.factor(Phi), flush=True)
        print('   B*Z =', sp.factor(pred), flush=True)
