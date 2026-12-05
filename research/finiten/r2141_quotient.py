# -*- coding: utf-8 -*-
"""R2141-A gate (fixed multiset arithmetic): quotient form of Delta_ef.

Delta_ef(H) = Z_{H/uv} Z_{H/vw} - Z_{H/uvw} Z_H  (multivariate, multiset monomials).
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')
from r2137_path import acyclic, cls_of


def poly(n, E, ident=None):
    if ident is None:
        ident = list(range(n))
    out = {}
    m = len(E)
    for r in range(m + 1):
        for S in combinations(range(m), r):
            par = {}

            def find(x):
                while par[x] != x:
                    par[x] = par[par[x]]
                    x = par[x]
                return x
            ok = True
            for i in S:
                a, b = ident[E[i][0]], ident[E[i][1]]
                for z in (a, b):
                    if z not in par:
                        par[z] = z
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            if ok:
                k = tuple(sorted(S))
                out[k] = out.get(k, 0) + 1
    return out


def pmul(P, Q):
    R = {}
    for a, ca in P.items():
        for b, cb in Q.items():
            k = tuple(sorted(a + b))
            R[k] = R.get(k, 0) + ca * cb
    return R


def padd(A, B, sgn=1):
    R = dict(A)
    for k, c in B.items():
        R[k] = R.get(k, 0) + sgn * c
    return {k: c for k, c in R.items() if c}


def ident_map(n, pairs):
    lab = list(range(n))
    for (a, b) in pairs:
        la, lb = lab[a], lab[b]
        if la != lb:
            lab = [la if x == lb else x for x in lab]
    uniq = {}
    return [uniq.setdefault(x, len(uniq)) for x in lab]


def delta_five(n, E, u, v, w):
    polys = {c: {} for c in ('1', 'uv', 'vw', 'uw', '5')}
    m = len(E)
    for r in range(m + 1):
        for S in combinations(range(m), r):
            if not acyclic(n, E, S):
                continue
            c = cls_of(n, E, frozenset(S), u, v, w)
            k = tuple(sorted(S))
            polys[c][k] = polys[c].get(k, 0) + 1
    a, b, c, e, nn = polys['uv'], polys['vw'], polys['uw'], polys['5'], polys['1']
    D = padd(pmul(a, b), pmul(c, a))
    D = padd(D, pmul(c, b))
    D = padd(D, pmul(c, c))
    D = padd(D, pmul(c, nn))
    D = padd(D, pmul(nn, e), -1)
    return D


def check(n, E, u, v, w):
    P0 = poly(n, E)
    P1 = poly(n, E, ident_map(n, [(u, v)]))
    P2 = poly(n, E, ident_map(n, [(v, w)]))
    P3 = poly(n, E, ident_map(n, [(u, v), (v, w)]))
    lhs = padd(pmul(P1, P2), pmul(P3, P0), -1)
    rhs = delta_five(n, E, u, v, w)
    return lhs == rhs


def main():
    cases = 0
    bad = 0
    for nv in (3, 4):
        pairs = list(combinations(range(nv), 2))
        for mask in range(1 << len(pairs)):
            E = [pairs[i] for i in range(len(pairs)) if (mask >> i) & 1]
            for u in range(nv):
                for v in range(nv):
                    if u == v:
                        continue
                    for w in range(nv):
                        if w in (u, v):
                            continue
                        cases += 1
                        if not check(nv, E, u, v, w):
                            bad += 1
                            if bad <= 3:
                                print('MISMATCH', nv, E, (u, v, w))
    print(f'exhaustive n<=4: cases={cases} mismatches={bad}')
    battery = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
        'Q3': (8, [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4),
                   (0, 4), (1, 5), (2, 6), (3, 7)], (0, 1, 6)),
    }
    for nm, (n, E, tr) in battery.items():
        print(f'{nm}: quotient-form identity {check(n, E, *tr)}')


if __name__ == '__main__':
    main()
