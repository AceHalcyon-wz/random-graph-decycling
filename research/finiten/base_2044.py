"""R2044: closed forms of T on small base-class graphs (factorisation search).
Base class: every edge touches {u,v,w}; uv, vw not edges.  Compute T symbolically and factor.
"""
import sympy as sp
import itertools
import collections

def five_counts(n, E, u, v, w):
    m = len(E)
    cnt = collections.defaultdict(lambda: sp.Integer(0))
    xs = sp.symbols('y0:%d' % m)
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
        su = {c: find(c) for c in (u, v, w)}
        same = (su[u] == su[v], su[u] == su[w], su[v] == su[w])
        tag = ('5' if same == (True, True, True) else
               'uv' if same == (True, False, False) else
               'uw' if same == (False, True, False) else
               'vw' if same == (False, False, True) else '1')
        cnt[tag] += wt
    return cnt, xs


def T_of(n, E, u, v, w):
    cnt, xs = five_counts(n, E, u, v, w)
    Z = sum(cnt[t] for t in ['1', 'uv', 'uw', 'vw', '5'])
    T = sp.expand(cnt['uv'] * cnt['vw'] + cnt['uw'] * (Z - cnt['5']) - cnt['5'] * cnt['1'])
    return T, xs


def show(name, n, E, u=0, v=1, w=2):
    T, xs = T_of(n, E, u, v, w)
    P = sp.Poly(T, *xs) if T != 0 else None
    nterm = len(P.terms()) if P else 0
    print('%-22s m=%d  terms=%d' % (name, len(E), nterm), flush=True)
    print('   T =', sp.factor(T), flush=True)


if __name__ == '__main__':
    # C6 base
    show('C6 (3 two-arm leaves)', 6, [(0, 3), (3, 1), (1, 4), (4, 2), (2, 5), (5, 0)])
    # C6 + uw edge
    show('C6 + uw', 6, [(0, 3), (3, 1), (1, 4), (4, 2), (2, 5), (5, 0), (0, 2)])
    # two uv-leaves, one uw, one vw
    E = [(0, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 2), (1, 6), (6, 2)]
    show('2uv+uw+vw', 7, E)
    # one uvw-leaf + three 2-arm leaves
    E = [(0, 3), (1, 3), (2, 3), (0, 4), (4, 1), (0, 5), (5, 2), (1, 6), (6, 2)]
    show('uvw+3 leaves', 7, E)
