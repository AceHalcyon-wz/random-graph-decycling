"""Decisive per-class additivity test on explicit instance:
E = [(0,2),(1,3),(2,4),(2,3)], triple (u,v,w)=(1,0,3), g=(2,4) (orig id 2)."""
import sys
from collections import defaultdict
sys.path.insert(0, '.')
from mtp_2012 import forests_masks


def five(n, edges, nv, u, v, w):
    cls = {t: 0 for t in ['1', 'uv', 'uw', 'vw', '5']}
    for mask in forests_masks(n, [(a, b) for (_, a, b) in edges]):
        par = list(range(n))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i, (orig, a, b) in enumerate(edges):
            if (mask >> i) & 1:
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
        su = {cc: find(cc) for cc in (u, v, w)}
        same = (su[u] == su[v], su[u] == su[w], su[v] == su[w])
        if same == (True, True, True):
            tag = '5'
        elif same == (True, False, False):
            tag = 'uv'
        elif same == (False, True, False):
            tag = 'uw'
        elif same == (False, False, True):
            tag = 'vw'
        else:
            tag = '1'
        cls[tag] += 1
    return cls


n, u, v, w = 5, 1, 0, 3
E = [(0, (0, 2)), (1, (1, 3)), (2, (2, 4)), (3, (2, 3))]
gi = 2
ga, gb = 2, 4
E1 = [e for i, e in enumerate(E) if i != gi]
E2 = []
for (orig, a, b) in E1:
    a2 = ga if a == gb else a
    b2 = ga if b == gb else b
    if a2 == b2:
        continue
    E2.append((orig, a2, b2))
fH = five(n, E, 4, u, v, w)
f1 = five(n, E1, 4, u, v, w)
f2 = five(n, E2, 4, u, v, w)
print('H   ', fH)
print('H-g ', f1)
print('H/g ', f2)
print('sum ', {k: f1[k] + f2[k] for k in f1})
print('per-class additive:', all(fH[k] == f1[k] + f2[k] for k in fH))
# also compute Delta3 by brute force over forests (R-based) for H
Z = a = b = c = d5 = 0
for mask in forests_masks(n, [(x, y) for (_, x, y) in E]):
    par = list(range(n))
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i, (orig, x, y) in enumerate(E):
        if (mask >> i) & 1:
            rx, ry = find(x), find(y)
            if rx != ry:
                par[rx] = ry
    Z += 1
    su = {cc: find(cc) for cc in (u, v, w)}
    uv = su[u] == su[v]
    uw = su[u] == su[w]
    vw = su[v] == su[w]
    a += uv and not uw and not vw
    b += vw and not uv and not uw
    c += uw and not uv and not vw
    d5 += uv and uw and vw
print('R-based: Z=%d Zuv=%d Zvw=%d Zuw=%d Z5=%d' % (Z, a, b, c, d5))
print('T-form value:', a * b + c * (Z - d5) - d5 * fH['1'])
