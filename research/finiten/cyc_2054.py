"""R2054: XB on cycles C_n with symbolic weights (same block as the triple).
For H = C_n, g any edge avoiding the triple: CROSS0 computed exactly and factored.
"""
import sys
import sympy as sp
sys.path.insert(0, '.')
from mtp_2012 import pmul_dict, forests_masks
from edge2_2040 import five, Tform, combine


def cross_of_cycle(n, triple, gi):
    E = [(i, i, (i + 1) % n) for i in range(n)]
    nv = n
    u, v, w = triple
    g_orig, ga, gb = E[gi]
    fH = five(n, E, nv, u, v, w)
    E1 = [e for e in E if e[0] != g_orig]
    f1 = five(n, E1, nv, u, v, w)
    E2 = []
    for (orig, a, b) in E1:
        a2 = ga if a == gb else a
        b2 = ga if b == gb else b
        if a2 != b2:
            E2.append((orig, a2, b2))
    f2 = five(n, E2, nv, u, v, w)
    pos = [pmul_dict(f1['uv'], f2['vw']), pmul_dict(f2['uv'], f1['vw']),
           pmul_dict(f1['uw'], f2['d']), pmul_dict(f2['uw'], f1['d'])]
    neg = [pmul_dict(f1['5'], f2['1']), pmul_dict(f2['5'], f1['1'])]
    cross = combine(*pos, *[{k: -x for k, x in t.items()} for t in neg])
    xs = sp.symbols('c0:%d' % n)
    poly = sp.Integer(0)
    for k, c in cross.items():
        m = sp.Integer(1)
        for i, e in enumerate(k):
            if e:
                m *= xs[i] ** e
        poly += c * m
    return sp.expand(poly), xs


for n, triple, gi in [(5, (0, 1, 2), 3), (6, (0, 2, 4), 1), (7, (0, 2, 4), 6), (8, (0, 2, 4), 6)]:
    P, xs = cross_of_cycle(n, triple, gi)
    Pol = sp.Poly(P, *xs)
    neg = sum(1 for _, c in Pol.terms() if c < 0)
    print('C%d triple=%s g=%d : #terms=%d neg=%d' % (n, triple, gi, len(Pol.terms()), neg), flush=True)
    print('    CROSS0 =', sp.factor(P), flush=True)
