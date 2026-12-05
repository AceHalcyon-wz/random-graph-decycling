# -*- coding: utf-8 -*-
"""R2138-D: minimal single-move width over ALL bad pairs on Q3 (five-cell family).

For each bad pair (F in class 1, G with v~w) enumerate A subset G\F by increasing
size (k=1..4) and record the first k with a good image (5-cell table).
Report the width distribution and the maximal width.
"""
import sys
from itertools import combinations
sys.path.insert(0, '.')

GOOD = {frozenset(('1', 'uw')): 1, frozenset(('uv', 'vw')): 1, frozenset(('uv', 'uw')): 1,
        frozenset(('vw', 'uw')): 1, frozenset(('uw', 'uw')): 1}


def acyclic(n, E, S):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def cls_of(n, E, F, u, v, w):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    x = f(u) == f(v)
    y = f(v) == f(w)
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if f(u) == f(w):
        return 'uw'
    return '1'


def good_cell(cA, cB):
    if cA == cB == 'uw':
        return True
    if cA != cB and frozenset((cA, cB)) in GOOD:
        return True
    return False


def forests(n, E):
    return [frozenset(S) for r in range(len(E) + 1)
            for S in combinations(range(len(E)), r) if acyclic(n, E, S)]


def run(name, n, E, u, v, w, maxk=5):
    Fs = forests(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    dist = {}
    worst = []
    for F in Fs:
        if cls[F] != '1':
            continue
        for G in Fs:
            if cls[G] != '5':
                continue
            pool = sorted(G - F)
            found = None
            for k in range(1, maxk + 1):
                if k > len(pool):
                    break
                for A in combinations(pool, k):
                    A = frozenset(A)
                    if not acyclic(n, E, F | A):
                        continue
                    if good_cell(cls_of(n, E, F | A, u, v, w), cls_of(n, E, G - A, u, v, w)):
                        found = k
                        break
                if found:
                    break
            key = found if found else '>%d' % maxk
            dist[key] = dist.get(key, 0) + 1
            if found and found >= 3 and len(worst) < 5:
                worst.append((k, [E[i] for i in sorted(F)], [E[i] for i in sorted(G)]))
    print(f'{name}: bad pairs={sum(dist.values())} width distribution={dist}')
    for t in worst:
        print('   width', t[0], 'F=', t[1], 'G=', t[2])


if __name__ == '__main__':
    Q3 = (8, [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4),
              (0, 4), (1, 5), (2, 6), (3, 7)])
    for t in [(0, 1, 6), (0, 2, 5), (0, 2, 4)]:
        run(f'Q3{t}', 8, Q3[1], *t)
