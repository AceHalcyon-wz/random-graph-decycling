"""R2044: test the factorisation conjecture on the base class:
    T(H) = [prod over uv-leaves (1+x_ux+x_vx)^2] * [prod over vw-leaves (1+x_vy+x_wy)^2] * Phi,
with Phi a polynomial (in uw-leaf, uvw-leaf and eps-uw-edge weights) with nonneg coefficients.
"""
import sympy as sp
import collections

def five_counts(n, E):
    m = len(E)
    xs = sp.symbols('z0:%d' % m)
    cnt = collections.defaultdict(lambda: sp.Integer(0))
    for mask in range(1 << m):
        par = list(range(n))
        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a
        ok = True
        for i, (a, b) in enumerate(E):
            if (mask >> i) & 1:
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        if not ok:
            continue
        wt = sp.Integer(1)
        for i in range(m):
            if (mask >> i) & 1:
                wt *= xs[i]
        su = {c: find(c) for c in (0, 1, 2)}
        same = (su[0] == su[1], su[0] == su[2], su[1] == su[2])
        tag = ('5' if same == (True, True, True) else
               'uv' if same == (True, False, False) else
               'uw' if same == (False, True, False) else
               'vw' if same == (False, False, True) else '1')
        cnt[tag] += wt
    return cnt, xs


def analyze(name, nV, leaves, eps=0):
    """leaves: list of (type, [edge-weight symbols]) ; type in 'uv','uw','vw','uvw'."""
    # build edge list with vertex numbering: u=0,v=1,w=2, leaves 3...
    E = []
    varidx = {}
    xs = sp.symbols('w0:%d' % 60)
    k = 0
    v = 3
    for (typ, _) in leaves:
        if typ == 'uv':
            E += [(0, v), (1, v)]
        elif typ == 'uw':
            E += [(0, v), (2, v)]
        elif typ == 'vw':
            E += [(1, v), (2, v)]
        elif typ == 'uvw':
            E += [(0, v), (1, v), (2, v)]
        v += 1
    if eps:
        E.append((0, 2))
    m = len(E)
    cnt, x = five_counts(nV, E)
    Z = sum(cnt[t] for t in ['1', 'uv', 'uw', 'vw', '5'])
    T = sp.expand(cnt['uv'] * cnt['vw'] + cnt['uw'] * (Z - cnt['5']) - cnt['5'] * cnt['1'])
    # collect squared factors over uv- and vw-leaves
    fac = sp.Integer(1)
    ptr = 0
    for (typ, _) in leaves:
        if typ == 'uv':
            fac *= (1 + x[ptr] + x[ptr + 1]) ** 2
            ptr += 2
        elif typ == 'uw':
            ptr += 2
        elif typ == 'vw':
            fac *= (1 + x[ptr] + x[ptr + 1]) ** 2
            ptr += 2
        elif typ == 'uvw':
            ptr += 3
    if eps:
        pass
    rem = sp.rem(sp.Poly(T, *x), sp.Poly(fac, *x)) if T != 0 else 0
    quo, r = sp.div(T, fac, *x)
    print('%-26s m=%d  divisible=%s  #terms(T)=%d  #terms(Phi)=%d' %
          (name, m, sp.simplify(r) == 0, len(sp.Poly(T, *x).terms()) if T != 0 else 0,
           len(sp.Poly(quo, *x).terms()) if quo != 0 else 0), flush=True)
    if quo != 0:
        P = sp.Poly(quo, *x)
        print('   Phi coeffs all nonneg:', all(c >= 0 for _, c in P.terms()), flush=True)
        print('   Phi =', sp.factor(quo), flush=True)


if __name__ == '__main__':
    analyze('C6', 6, [('uv', 0), ('uw', 0), ('vw', 0)])
    analyze('2uv+uw+vw', 7, [('uv', 0), ('uv', 0), ('uw', 0), ('vw', 0)])
    analyze('uv+2uw+vw', 7, [('uv', 0), ('uw', 0), ('uw', 0), ('vw', 0)])
    analyze('uv+uw+vw+uvw', 7, [('uv', 0), ('uw', 0), ('vw', 0), ('uvw', 0)])
    analyze('2uvw+uv+vw', 8, [('uvw', 0), ('uvw', 0), ('uv', 0), ('vw', 0)])
    analyze('uv+uw+vw eps', 6, [('uv', 0), ('uw', 0), ('vw', 0)], eps=1)
