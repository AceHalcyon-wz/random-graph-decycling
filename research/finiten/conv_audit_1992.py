"""Convention audit: authoritative Delta (five types) vs contraction Delta vs Cov definition.

triangle: vertices 0,1,2; e=(0,1), f=(1,2), w-terminal = 2 (closing edge (0,2) IS present here).
theta(2,2,2): s=0,t=1, mids u,v,w; e=(0,u), f=(0,v), g=(0,w).
"""
import sys
import numpy as np
sys.path.insert(0, '.')
from type_engine import five_types, delta_poly, polymul, polyadd
from b_c_structure import delta_of, contract_labels, Zof

def forest_poly(n, edges):
    # exact Z coefficients by brute force (edges as (a,b) pairs)
    m = len(edges)
    cnt = [0] * (m + 1)
    for mask in range(1 << m):
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        k = 0
        for i in range(m):
            if (mask >> i) & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
                k += 1
        if ok:
            cnt[k] += 1
    return cnt

def cov_delta(n, edges, ie, jf):
    Z = forest_poly(n, edges)
    Ze = forest_poly(n, [edges[i] for i in range(len(edges)) if i != ie])
    Zf = forest_poly(n, [edges[i] for i in range(len(edges)) if i != jf])
    Zef = forest_poly(n, [edges[i] for i in range(len(edges)) if i not in (ie, jf)])
    # P(e)= (Z - Z_{-e})/Z ; P(e^f) = (Z - Z_{-e} - Z_{-f} + Z_{-e-f})/Z
    # Cov*Z^2 = (Z-Ze-Zf+Zef)*Z - (Z-Ze)(Z-Zf) = Z*Zef - Ze*Zf
    def pm(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out
    def ps(a, b):
        L = max(len(a), len(b))
        return [(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(L)]
    num = ps(pm(Z, Zef), pm(Ze, Zf))  # = Cov * Z^2
    # Cov = -t^2 Delta / Z^2  =>  Delta = -num / t^2
    assert num[0] == 0 and num[1] == 0, num[:3]
    return [-x for x in num[2:]]

def show(name, p):
    print(name, p[:14])

# triangle
n = 3; edges = [(0, 1), (1, 2), (0, 2)]
d_true = cov_delta(n, edges, 0, 1)
d_te, ok, types = delta_poly(n, edges, 0, 1, 2)
print('triangle five_types A,B,Bp,E,D =', [list(x) for x in types])
show('triangle Delta_cov      ', d_true)
show('triangle Delta_typeengine', list(d_te))
lab = [(a, b, i) for i, (a, b) in enumerate(edges)]
show('triangle Delta_contract  ', delta_of(n, lab, 0, 1))

# theta(2,2,2) = K_{2,3}
def theta(a, b, c):
    nn = 2
    paths = []
    for L in (a, b, c):
        vs = [0]
        for _ in range(L - 1):
            vs.append(nn); nn += 1
        vs.append(1)
        paths.append(vs)
    ee = []
    for vs in paths:
        for i in range(len(vs) - 1):
            ee.append((vs[i], vs[i + 1]))
    return nn, ee, paths

nn, ee, paths = theta(2, 2, 2)
print('theta222 n,m', nn, len(ee), ee)
# e = first edge P1 (0,u), f = first edge P2 (0,v), terminals: e=(u,0), f=(0,v) => u=u1, v=0, w=v1
# edge ids: 0:(0,u1) 2:(0,v1)? list order: P1 edges first
print('paths', paths)
e_id = 0  # (0,u1)
# f = first edge of P2 = (0,v1) which is index 2 (P1 has 2 edges)
f_id = 2
u1 = ee[e_id][1]
v0 = 0
w1 = ee[f_id][1]
print('terminals u,v,w =', u1, v0, w1, 'closing edge present?', (u1, w1) in ee or (w1, u1) in ee)
d_true = cov_delta(nn, ee, e_id, f_id)
d_te, ok2, types2 = delta_poly(nn, ee, u1, v0, w1)
lab = [(a, b, i) for i, (a, b) in enumerate(ee)]
show('theta222 Delta_cov      ', d_true)
show('theta222 Delta_typeengine', list(d_te))
show('theta222 Delta_contract  ', delta_of(nn, lab, e_id, f_id))
print('ratio cov/contract:', [a // b if b else None for a, b in zip(d_true[:8], delta_of(nn, lab, e_id, f_id)[:8])])
