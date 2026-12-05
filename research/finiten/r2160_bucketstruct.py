# -*- coding: utf-8 -*-
"""R2160: exploratory invariance of the per-bucket coefficient [x^mu] Delta.

For a small graph, compute per bucket (multigraph mu) the coefficient and a few
structural predicates of mu (connected, 2-connected, terminals in one block,
cyclomatic number, whether mu has a u-v path, etc.), and tabulate.
"""
import sys
sys.path.insert(0, '.')
from r2158_ab_hall import acyclic, comp, cls


def mu_graph(n, E, mu_support, mu_double):
    """edge multiset as list of (a,b) with multiplicity 2 for double."""
    ed = []
    for i in range(len(E)):
        if mu_support >> i & 1:
            ed.append(E[i])
            if mu_double >> i & 1:
                ed.append(E[i])
    return ed


def conn_all(n, ed):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for (a, b) in ed:
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    return len({f(x) for x in range(n)})


def two_conn(n, ed):
    # brute: removing any single vertex keeps the rest on the terminals connected?
    def one(missing):
        par = list(range(n))

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for (a, b) in ed:
            if a == missing or b == missing:
                continue
            ra, rb = f(a), f(b)
            if ra != rb:
                par[ra] = rb
        return par
    base = one(-1)
    return all(len({one(v)[x] for x in range(n)}) == 1 for v in range(n))


def run(name, n, E, u, v, w):
    m = len(E)
    N = 1 << m
    Fs = [x for x in range(N) if acyclic(n, E, x)]
    c = {x: cls(comp(n, E, x), u, v, w) for x in Fs}
    buckets = {}
    for F in Fs:
        for G in Fs:
            mu = (F | G, F & G)
            cf, cg = c[F], c[G]
            wt = 0
            if cf == '1' and cg == '5':
                wt = -1
            elif (cf == 'uv' and cg == 'vw') or (cf == 'uv' and cg == 'uw') \
                    or (cf == 'vw' and cg == 'uw') or (cf == 'uw' and cg in ('uw', '1')):
                wt = 1
            if mu not in buckets:
                buckets[mu] = [0, 0, 0]
            buckets[mu][0] += wt
            buckets[mu][1] += 1
            if cf == '1':
                buckets[mu][2] += 1
    rows = []
    for mu, (coef, cnt, nb) in buckets.items():
        ed = mu_graph(n, E, *mu)
        mcnt = len(ed)
        cc = conn_all(n, ed)
        tc = two_conn(n, ed)
        rows.append((coef, cnt, nb, mcnt, cc == 1, tc, mu))
    # tabulate coef by (connected, 2conn)
    from collections import Counter
    tab = Counter()
    for (coef, cnt, nb, mc, isconn, istwo, mu) in rows:
        tab[(isconn, istwo)] += 1
        tab[('neg', isconn, istwo)] += 1 if coef < 0 else 0
        tab[('zero', isconn, istwo)] += 1 if coef == 0 else 0
    print(name, 'buckets', len(rows))
    for k in sorted([[x for x in key] for key in tab], key=str):
        pass
    neg = sum(1 for r in rows if r[0] < 0)
    zero = sum(1 for r in rows if r[0] == 0)
    pos = sum(1 for r in rows if r[0] > 0)
    print(f'  coef<0: {neg}, =0: {zero}, >0: {pos}')
    keyset = sorted({(r[4], r[5]) for r in rows})
    for (isconn, istwo) in keyset:
        sub = [r for r in rows if (r[4], r[5]) == (isconn, istwo)]
        print(f'  connected={isconn} 2conn={istwo}: n={len(sub)} '
              f'zero={sum(1 for r in sub if r[0]==0)} mincoef={min(r[0] for r in sub)}')


if __name__ == '__main__':
    graphs = {
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
