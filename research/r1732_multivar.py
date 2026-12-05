# -*- coding: utf-8 -*-
"""R1732: multivariate (per-edge weight) coefficient census of  A_P(g;s,t).

R1252/R1255:  Delta_ef >=_coeff 0 (MULTIVARIATE, per-edge weights) holds  iff  G is
series-parallel.  R1725-B factorises Delta_ef = A_H(e) A_M(f) for 2-cut separated
pairs.  If A itself is multivariate-coefficientwise nonnegative, then the negative
multivariate coefficients of Delta are CONFINED to pairs inside a 3-connected core --
a sharp localisation of the R1252/R1255 dichotomy.

Polynomials are dicts {exponent tuple over the m edges : integer coefficient}.
"""
from __future__ import annotations
import itertools, json, os, random, sys

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def add(p, q, sgn=1):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + sgn * v
    return {k: v for k, v in r.items() if v}


def mul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple(a + b for a, b in zip(k1, k2))
            r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v}


def zS_multi(n, edges, forbid=(), forced=(), mode='all', s=None, t=None):
    m = len(edges)
    zero = tuple([0] * m)
    fr = [i for i in range(m) if i not in forbid and i not in forced]
    out = {}
    # z_S convention (D-275): the forced edges carry NO weight, they only impose
    # "F' u S is a forest"; only the free part F' contributes a monomial.
    base = list(zero)
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    okf = True
    for i in forced:
        u, v = edges[i]
        ru, rv = find(u), find(v)
        if ru == rv:
            okf = False
            break
        par[ru] = rv
    if not okf:
        return {}
    stack = [(0, tuple(base), tuple(par))]
    tot = {}

    def rec(k, mono, par):
        if k == len(fr):
            if mode != 'all':
                # connectivity in this forest
                pp = list(par)

                def f2(x):
                    while pp[x] != x:
                        x = pp[x]
                    return x
                c = f2(s) == f2(t)
                if (mode == 'conn') != c:
                    return
            tot[mono] = tot.get(mono, 0) + 1
            return
        i = fr[k]
        pp = list(par)

        def f3(x):
            while pp[x] != x:
                x = pp[x]
            return x
        ru, rv = f3(edges[i][0]), f3(edges[i][1])
        if ru != rv:
            pp2 = list(pp)
            pp2[ru] = rv
            mono2 = list(mono)
            mono2[i] += 1
            rec(k + 1, tuple(mono2), tuple(pp2))
        rec(k + 1, mono, tuple(pp))
    rec(0, tuple(base), tuple(par))
    return tot


def A_multi(n, edges, g, s, t):
    Z = zS_multi(n, edges)
    Zc = zS_multi(n, edges, mode='conn', s=s, t=t)
    Zg = zS_multi(n, edges, forced=(g,))
    Zgc = zS_multi(n, edges, forced=(g,), mode='conn', s=s, t=t)
    Zd = add(Z, Zc, -1)
    Zdg = add(Zg, Zgc, -1)
    return add(mul(Zd, Zgc), mul(Zc, Zdg), -1)


def delta_multi(n, edges, e, f):
    z00 = zS_multi(n, edges, forbid=(e, f))
    z10 = zS_multi(n, edges, forbid=(f,), forced=(e,))
    z01 = zS_multi(n, edges, forbid=(e,), forced=(f,))
    z11 = zS_multi(n, edges, forced=(e, f))
    return add(mul(z10, z01), mul(z00, z11), -1)


def main():
    rng = random.Random(4271)
    A_neg = A_tot = 0
    D_neg = D_tot = 0
    firstA = None
    for _ in range(40):
        n = rng.randint(4, 6)
        m = rng.randint(n - 1, min(2 * n - 2, 7))
        es = [(i, i + 1) for i in range(n - 1)]
        while len(es) < m:
            u, v = rng.randrange(n), rng.randrange(n)
            if u != v:
                es.append((min(u, v), max(u, v)))
        if m > 7:
            continue
        s, t = rng.sample(range(n), 2)
        for g in range(m):
            A = A_multi(n, es, g, s, t)
            A_tot += 1
            neg = [k for k, c in A.items() if c < 0]
            if neg:
                A_neg += 1
                if firstA is None:
                    firstA = dict(n=n, m=m, s=s, t=t, g=g, edges=list(es), terms={str(k): c for k, c in A.items() if c < 0})
        for (e, f) in itertools.combinations(range(m), 2):
            D = delta_multi(n, es, e, f)
            D_tot += 1
            if any(c < 0 for c in D.values()):
                D_neg += 1
    print('multivariate census: A has a negative monomial in %d / %d ;'
          ' Delta has a negative monomial in %d / %d' % (A_neg, A_tot, D_neg, D_tot))
    if firstA:
        print('  first A violation:', firstA)
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(A_neg=A_neg, A_tot=A_tot, D_neg=D_neg, D_tot=D_tot, firstA=firstA),
              open(os.path.join(OUT, 'r1732_multivar.json'), 'w'), default=str)


if __name__ == '__main__':
    main()
