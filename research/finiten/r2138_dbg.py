# -*- coding: utf-8 -*-
"""R2138-C: anatomy of the Q3 bucket where the width-2 five-cell family fails."""
import sys
from itertools import combinations
sys.path.insert(0, '.')
from r2137_path import acyclic, cls_of, forests

GOOD = {frozenset(('1', 'uw')): 1, frozenset(('uv', 'vw')): 1, frozenset(('uv', 'uw')): 1,
        frozenset(('vw', 'uw')): 1, frozenset(('uw', 'uw')): 1}

Q3 = (8, [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4),
          (0, 4), (1, 5), (2, 6), (3, 7)])
u, v, w = 0, 1, 6
mu_target = [(1, 3), (3, 2), (2, 0), (4, 5), (6, 4), (1, 5)]

n, E = Q3
idx = {frozenset(e): i for i, e in enumerate(E)}
mu = tuple(sorted(idx[frozenset(e)] for e in mu_target))
Fs = forests(n, E)
cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}

pairs = []
for F in Fs:
    tF = tuple(sorted(F))
    ok = all(tF.count(i) <= mu.count(i) for i in set(tF))
    if not ok:
        continue
    rem = list(mu)
    for i in tF:
        rem.remove(i)
    G = frozenset(rem)
    if G not in cls:
        continue
    pairs.append((F, G))
seen = set()
uniq = []
for (F, G) in pairs:
    key = (tuple(sorted(F)), tuple(sorted(G)))
    if key in seen:
        continue
    seen.add(key)
    uniq.append((F, G))
print('bucket pairs:', len(uniq))
for (F, G) in uniq:
    cf, cg = cls[F], cls[G]
    cell = ''
    if cf == '1' and cg == '5':
        cell = 'BAD(1,5)'
    else:
        k = frozenset((cf, cg)) if cf != cg else frozenset((cf,))
        if cf == cg == 'uw':
            cell = 'GOOD(uw,uw)'
        elif cf != cg and k in GOOD:
            cell = 'GOOD'
    print(f'  F={[E[i] for i in sorted(F)]} ({cf}) | G={[E[i] for i in sorted(G)]} ({cg}) | {cell}')
# for the bad pair, minimal legal A
for (F, G) in uniq:
    if cls[F] != '1' or cls[G] != '5':
        continue
    print('BAD pair:', [E[i] for i in sorted(F)], [E[i] for i in sorted(G)])
    pool = sorted(G - F)
    for k in range(1, len(pool) + 1):
        hits = []
        for A in combinations(pool, k):
            A = frozenset(A)
            if not acyclic(n, E, F | A):
                continue
            cA = cls_of(n, E, F | A, u, v, w)
            cB = cls_of(n, E, G - A, u, v, w)
            key = frozenset((cA, cB)) if cA != cB else frozenset((cA,))
            if (cA == cB == 'uw') or (cA != cB and key in GOOD):
                hits.append((sorted(A), cA, cB))
        if hits:
            print('  min |A| =', k, 'examples:', [([E[i] for i in h[0]], h[1], h[2]) for h in hits[:6]])
            break
    else:
        print('  NO legal A at any width')
