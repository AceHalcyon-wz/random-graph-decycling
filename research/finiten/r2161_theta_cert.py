# -*- coding: utf-8 -*-
"""R2160-A v2: theta family, correct connectivity via the contracted 5-vertex graph.

Vertices s,t,u,v,w.  Edges of the contracted connectivity graph:
  s-u iff x_u, s-v iff x_v, s-w iff x_w  (short edges)
  u-t iff S1,  v-t iff S2,  w-t iff S3     (complete long segments)
Weight of the forest: q^{|x|} prod_{i in S} Q_i prod_{i not in S} D_i.
Cycle-free: not(x_u x_v S1 S2), not(x_u x_w S1 S3), not(x_v x_w S2 S3).
"""
import sympy as sp
from itertools import product

q, Q1, Q2, Q3, D1, D2, D3 = sp.symbols('q Q1 Q2 Q3 D1 D2 D3')


def cls5(xu, xv, xw, s1, s2, s3):
    par = {v: v for v in 'stuvw'}

    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a

    def un(a, b):
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    for e, on in (((('s', 'u')), xu), (('s', 'v'), xv), (('s', 'w'), xw),
                  (('u', 't'), s1), (('v', 't'), s2), (('w', 't'), s3)):
        if on:
            un(*e)
    uv = f('u') == f('v')
    vw = f('v') == f('w')
    uw = f('u') == f('w')
    if uv and vw:
        return '5'
    if uv:
        return 'uv'
    if vw:
        return 'vw'
    if uw:
        return 'uw'
    return '1'


def class_counts_symbolic():
    D = {'1': sp.Integer(0), 'uv': sp.Integer(0), 'vw': sp.Integer(0),
         'uw': sp.Integer(0), '5': sp.Integer(0)}
    for x in product([0, 1], repeat=3):
        xu, xv, xw = x
        for S in product([0, 1], repeat=3):
            s1, s2, s3 = S
            if xu and xv and s1 and s2:
                continue
            if xu and xw and s1 and s3:
                continue
            if xv and xw and s2 and s3:
                continue
            w = q ** (xu + xv + xw)
            for bit, Qs, Ds in ((s1, Q1, D1), (s2, Q2, D2), (s3, Q3, D3)):
                w *= Qs if bit else Ds
            D[cls5(xu, xv, xw, s1, s2, s3)] += w
    return D


def verify(a, b, c, D):
    import sys
    sys.path.insert(0, '.')
    from r2155_theta import theta, counts
    n, EE, tr = theta(a, b, c, (1, 1, 1))
    Zb, Cb = counts(n, EE, *tr)
    t = sp.symbols('t')
    zp = lambda arr: sum(v * t ** i for i, v in enumerate(arr))
    bf = {'1': zp(Cb['1']), 'uv': zp(Cb['uv']), 'vw': zp(Cb['vw']),
          'uw': zp(Cb['uw']), '5': zp(Cb['5'])}
    subs = {q: t, Q1: t ** (a - 1), Q2: t ** (b - 1), Q3: t ** (c - 1),
            D1: (1 + t) ** (a - 1) - t ** (a - 1),
            D2: (1 + t) ** (b - 1) - t ** (b - 1),
            D3: (1 + t) ** (c - 1) - t ** (c - 1)}
    ok = True
    for name in ('1', 'uv', 'vw', 'uw', '5'):
        if sp.expand(D[name].subs(subs) - bf[name]) != 0:
            ok = False
            print('   mismatch', (a, b, c), name)
    return ok


if __name__ == '__main__':
    D = class_counts_symbolic()
    for abc in [(2, 2, 2), (2, 2, 3), (2, 3, 4), (3, 3, 3), (3, 4, 5)]:
        print('verify', abc, verify(*abc, D))
    a, b, c, w, e = D['uv'], D['vw'], D['uw'], D['1'], D['5']
    n1 = a + b + c + w + e
    Tc = sp.expand(a * b + a * w + b * w + w ** 2 + w * n1 - n1 * e)
    P = sp.Poly(Tc, q, Q1, Q2, Q3, D1, D2, D3)
    neg = [(m, cc) for m, cc in P.terms() if cc < 0]
    print('T_c monomials:', len(P.terms()), 'negative:', len(neg))
    for m, cc in neg[:8]:
        print('   neg', m, cc)
