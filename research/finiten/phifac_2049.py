"""R2049: factorisation census of Phi on mixed uvw cases.
For each instance, print factor list of Phi and whether every irreducible factor has nonneg coeffs.
"""
import sys
import sympy as sp
sys.path.insert(0, '.')
from fac_2044 import five_counts


def Phi_of(leaves, eps=0):
    E = []
    v = 3
    for typ in leaves:
        if typ == 'uv':
            E += [(0, v), (1, v)]
        elif typ == 'vw':
            E += [(1, v), (2, v)]
        elif typ == 'uw':
            E += [(0, v), (2, v)]
        elif typ == 'uvw':
            E += [(0, v), (1, v), (2, v)]
        v += 1
    if eps:
        E.append((0, 2))
    n = v
    cnt, x = five_counts(n, E)
    Z = sum(cnt[t] for t in ['1', 'uv', 'uw', 'vw', '5'])
    T = sp.expand(cnt['uv'] * cnt['vw'] + cnt['uw'] * (Z - cnt['5']) - cnt['5'] * cnt['1'])
    fac = sp.Integer(1)
    ptr = 0
    for typ in leaves:
        if typ in ('uv', 'vw'):
            fac *= (1 + x[ptr] + x[ptr + 1]) ** 2
            ptr += 2
        elif typ == 'uw':
            ptr += 2
        else:
            ptr += 3
    quo, r = sp.div(T, fac, *x)
    return sp.expand(quo), x, r


def rep(name, leaves, eps=0):
    Phi, x, r = Phi_of(leaves, eps)
    P = sp.Poly(Phi, *x)
    neg = sum(1 for _, c in P.terms() if c < 0)
    fl = sp.factor_list(Phi, *x)
    coef = fl[0]
    facs = [(f, e) for (f, e) in fl[1]]
    allnn = True
    for (f, e) in facs:
        Pf = sp.Poly(f, *x)
        if not all(c >= 0 for _, c in Pf.terms()):
            allnn = False
    print('%-20s rem0=%s #terms=%d neg=%d const=%s nfac=%d allfactors_nonneg=%s' %
          (name, sp.simplify(r) == 0, len(P.terms()), neg, coef, len(facs), allnn), flush=True)
    if not allnn:
        for (f, e) in facs:
            Pf = sp.Poly(f, *x)
            nn = all(c >= 0 for _, c in Pf.terms())
            print('    factor^%d  #terms=%d  nonneg=%s' % (e, len(Pf.terms()), nn), flush=True)


if __name__ == '__main__':
    rep('uvw + uw', ['uv', 'vw', 'uvw', 'uw'])
    rep('2uvw', ['uv', 'vw', 'uvw', 'uvw'])
    rep('2uvw + uw', ['uv', 'vw', 'uvw', 'uvw', 'uw'])
    rep('uvw + 2uw', ['uv', 'vw', 'uvw', 'uw', 'uw'])
    rep('2uvw + eps', ['uv', 'vw', 'uvw', 'uvw'], 1)
    rep('uvw + uw + eps', ['uv', 'vw', 'uvw', 'uw'], 1)
