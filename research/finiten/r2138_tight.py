# -*- coding: utf-8 -*-
"""R2138-A: characterise TIGHT buckets (coef=0 in the A/B bookkeeping).

Conjecture: coef(mu) = 0 iff the multiset mu is acyclic as a multigraph
(i.e. mu is a forest, no doubled edge, no cycle).  Test: count per graph
  tight-but-cyclic, loose-but-forest.
"""
import sys
from itertools import combinations
sys.path.insert(0, '.')
from r2137_path import acyclic, cls_of, forests


def mu_acyclic(n, E, mu):
    return acyclic(n, E, mu)      # DSU rejects parallel doubles and cycles


def run(name, n, E, u, v, w):
    Fs = forests(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    buckets = {}
    for F in Fs:
        for G in Fs:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
    stat = dict(b=len(buckets), tight=0, loose=0, tight_cyclic=0, loose_forest=0,
                tight_forest=0, loose_cyclic=0)
    ex1, ex2 = [], []
    for mu, pairs in buckets.items():
        A = B = 0
        for (F, G) in pairs:
            if cls[F] in ('1', 'uw', 'vw') and cls[G] in ('1', 'uv', 'uw'):
                A += 1
            if cls[F] == '1':
                B += 1
        tight = (A == B)
        forest = mu_acyclic(n, E, mu)
        if tight:
            stat['tight'] += 1
            if forest:
                stat['tight_forest'] += 1
            else:
                stat['tight_cyclic'] += 1
                if len(ex1) < 3:
                    ex1.append((mu, A, B))
        else:
            stat['loose'] += 1
            if forest:
                stat['loose_forest'] += 1
                if len(ex2) < 3:
                    ex2.append((mu, A, B))
            else:
                stat['loose_cyclic'] += 1
    print(f'{name}: buckets={stat["b"]} tight={stat["tight"]} '
          f'(forest {stat["tight_forest"]}, cyclic {stat["tight_cyclic"]}) | '
          f'loose={stat["loose"]} (forest {stat["loose_forest"]}, cyclic {stat["loose_cyclic"]})')
    for t in ex1:
        print('   TIGHT-CYCLIC', [E[i] for i in t[0]], 'A,B=', t[1], t[2])
    for t in ex2:
        print('   LOOSE-FOREST', [E[i] for i in t[0]], 'A,B=', t[1], t[2])


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
