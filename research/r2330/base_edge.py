# -*- coding: utf-8 -*-
"""Single-nonterminal-edge base case: corrected factor model with multiplicities.

Factor model for a base graph (every edge incident to a mark):
  bundles between marks 0,1,2: g=1, alpha=m_01 t, beta=m_12 t, gamma=m_02 t, eps=0
  star at nonterminal x with multiplicities (m0,m1,m2):
      g = 1+(m0+m1+m2)t
      alpha=m0*m1*t^2, beta=m1*m2*t^2, gamma=m0*m2*t^2, eps=m0*m1*m2*t^3
  G = prod g_f
  n = G;  a=G*A, b=G*B, c=G*C  with A=sum alpha/g, B=sum beta/g, C=sum gamma/g
  W=sum eps/g, Q=sum (alpha beta+alpha gamma+beta gamma)/g^2
  e = G*(W + A*B + A*C + B*C - Q)
  Z = n+a+b+c+e
  Tc = G^2*(C^2+C+Q-W)
"""
import random
import sympy as sp
t = sp.symbols('t')


def factor_data(factors):
    G = sp.Integer(1)
    A = B = C = W = Q = sp.Integer(0)
    for (kind, m) in factors:
        if kind == 'b01':
            g, al, be, ga, ep = sp.Integer(1), m*t, sp.Integer(0), sp.Integer(0), sp.Integer(0)
        elif kind == 'b12':
            g, al, be, ga, ep = sp.Integer(1), sp.Integer(0), m*t, sp.Integer(0), sp.Integer(0)
        elif kind == 'b02':
            g, al, be, ga, ep = sp.Integer(1), sp.Integer(0), sp.Integer(0), m*t, sp.Integer(0)
        elif kind == 'star':
            m0, m1, m2 = m
            g = 1 + (m0+m1+m2)*t
            al = m0*m1*t**2
            be = m1*m2*t**2
            ga = m0*m2*t**2
            ep = m0*m1*m2*t**3
        else:
            raise ValueError(kind)
        G = sp.expand(G*g)
        A += sp.cancel(al/g)
        B += sp.cancel(be/g)
        C += sp.cancel(ga/g)
        W += sp.cancel(ep/g)
        Q += sp.cancel((al*be + al*ga + be*ga)/g**2)
    return sp.expand(G), A, B, C, sp.expand(W), Q


def classes_from_factors(factors):
    G, A, B, C, W, Q = factor_data(factors)
    n = G
    a = sp.expand(G*A)
    b = sp.expand(G*B)
    c = sp.expand(G*C)
    e = sp.expand(G*(W + A*B + A*C + B*C - Q))
    return {'n': sp.expand(n), 'a': a, 'b': b, 'c': c, 'e': e}


def Tc(c):
    n, a, b, cc, e = c['n'], c['a'], c['b'], c['c'], c['e']
    return sp.expand((n+b+cc)*(n+a+cc) - n*(n+a+b+cc+e))


def class_from_support(support, marks=(0, 1, 2)):
    """support: list of (i,j,m). At most one edge per parallel class (forest)."""
    u, v, w = marks
    tot = {'n': sp.Integer(0), 'a': sp.Integer(0), 'b': sp.Integer(0),
           'c': sp.Integer(0), 'e': sp.Integer(0)}
    k = len(support)
    nv = max(max(i, j) for (i, j, m) in support) + 1
    for mask in range(1 << k):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        wt = sp.Integer(1)
        for idx in range(k):
            if not (mask >> idx) & 1:
                continue
            i, j, m = support[idx]
            ri, rj = find(i), find(j)
            if ri == rj:
                ok = False
                break
            par[ri] = rj
            wt *= m*t
        if not ok:
            continue
        ru, rv, rw = find(u), find(v), find(w)
        uv, vw, uw = ru == rv, rv == rw, ru == rw
        if uv and vw:
            cl = 'e'
        elif uv:
            cl = 'a'
        elif vw:
            cl = 'b'
        elif uw:
            cl = 'c'
        else:
            cl = 'n'
        tot[cl] += wt
    return {k: sp.expand(v) for k, v in tot.items()}


def factors_of_support(support, marks=(0, 1, 2)):
    """Convert an explicit base multigraph into factor list (multiplicities)."""
    u, v, w = marks
    nv = max(max(i, j) for (i, j, m) in support) + 1
    factors = []
    bundles = {(u, v): 'b01', (v, w): 'b12', (u, w): 'b02'}
    seen = set()
    for (i, j, m) in support:
        key = tuple(sorted((i, j)))
        if i in marks and j in marks:
            if key not in seen:
                seen.add(key)
                factors.append((bundles[key], m))
    for x in range(nv):
        if x in marks:
            continue
        mul = [0, 0, 0]
        for (i, j, m) in support:
            if i == x and j in marks:
                mul[marks.index(j)] += m
            elif j == x and i in marks:
                mul[marks.index(i)] += m
        if any(mul):
            factors.append(('star', tuple(mul)))
    return factors


def rand_support(rng, nstars, maxmult=2, bundles=True, maxb=2):
    support = []
    base = 3
    if bundles:
        for (a, b) in [(0, 1), (1, 2), (0, 2)]:
            m = rng.randint(0, maxb)
            if m:
                support.append((a, b, m))
    for s in range(nstars):
        x = base + s
        for tm in range(3):
            m = rng.randint(0, maxmult)
            if m:
                support.append((x, tm, m))
    return support


def check_formula(trials=60, seed=1):
    rng = random.Random(seed)
    bad = 0
    for tr in range(trials):
        ns = rng.randint(1, 3)
        sup = rand_support(rng, ns)
        if not sup:
            continue
        c1 = class_from_support(sup)
        c2 = classes_from_factors(factors_of_support(sup))
        ok = all(sp.simplify(c1[k]-c2[k]) == 0 for k in 'nabce')
        if not ok:
            bad += 1
            print('MISMATCH', sup)
            for k in 'nabce':
                d = sp.expand(c1[k]-c2[k])
                if d != 0:
                    print(' ', k, d)
    print('formula check:', trials, 'trials, mismatches =', bad)
    return bad


def Ch_from_factors(common, mu, nu):
    """B = common + star(mu) + star(nu); B' = common + star(mu+nu)."""
    c0 = classes_from_factors(common + [('star', tuple(mu)), ('star', tuple(nu))])
    c1 = classes_from_factors(common + [('star', tuple(mu[i]+nu[i] for i in range(3)))])
    X0 = sp.expand(c0['n']+c0['b']+c0['c'])
    Y0 = sp.expand(c0['n']+c0['a']+c0['c'])
    Z0 = sp.expand(c0['n']+c0['a']+c0['b']+c0['c']+c0['e'])
    X1 = sp.expand(c1['n']+c1['b']+c1['c'])
    Y1 = sp.expand(c1['n']+c1['a']+c1['c'])
    Z1 = sp.expand(c1['n']+c1['a']+c1['b']+c1['c']+c1['e'])
    return sp.expand(X0*Y1 + X1*Y0 - c0['n']*Z1 - c1['n']*Z0), (c0, c1)


def coeff_nonneg(p):
    p = sp.cancel(sp.together(sp.expand(p)))
    num, den = sp.fraction(p)
    if sp.simplify(den - 1) != 0:
        raise ValueError('non-polynomial: %s' % den)
    cs = sp.Poly(sp.expand(num), t).all_coeffs()
    return all(c >= 0 for c in cs)


def gate(trials=150, seed=2):
    rng = random.Random(seed)
    neg = 0
    tested = 0
    for tr in range(trials):
        ncommon = rng.randint(0, 2)
        common = []
        if rng.random() < 0.5:
            for (k, mx) in [('b01', 2), ('b12', 2), ('b02', 2)]:
                m = rng.randint(0, mx)
                if m:
                    common.append((k, m))
        for s in range(ncommon):
            common.append(('star', tuple(rng.randint(0, 2) for _ in range(3))))
        mu = tuple(rng.randint(0, 3) for _ in range(3))
        nu = tuple(rng.randint(0, 3) for _ in range(3))
        if sum(mu) == 0 or sum(nu) == 0:
            continue
        C, _ = Ch_from_factors(common, mu, nu)
        tested += 1
        if not coeff_nonneg(C):
            neg += 1
            print('NEG', common, mu, nu, sp.factor(C))
    print('Ch gate:', tested, 'cases, negative =', neg)
    return neg


if __name__ == '__main__':
    check_formula()
    # concrete example: H-h stars mu=(0,1,2), nu=(1,2,1)
    mu, nu = (0, 1, 2), (1, 2, 1)
    c = classes_from_factors([('star', mu), ('star', nu)])
    print('example B classes:')
    for k in 'nabce':
        print(' ', k, sp.factor(c[k]))
    print('example Tc(B):', sp.factor(Tc(c)))
    support = [(3, 1, 1), (3, 2, 2), (4, 0, 1), (4, 1, 2), (4, 2, 1)]
    cb = class_from_support(support)
    print('brute B == factor B:',
          all(sp.expand(cb[k]-c[k]) == 0 for k in 'nabce'))
    C, _ = Ch_from_factors([], mu, nu)
    print('example Ch:', sp.factor(C))
    gate()
