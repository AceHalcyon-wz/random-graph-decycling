"""R2133b: canonical transfer rule and injectivity test.

For each bad orbit {F in class 1, G in class 5} (unordered pair, F u G = mu):
candidate transfers A subset of G with |A| <= 2, F u A forest, and
(class(F u A), class(G - A)) in GOOD (S >= 1).
Rule: choose A with minimal |A|, then lexicographically minimal by sorted edge index.
Map to the good orbit {F u A, G - A}; good orbit capacity = S(class pair) in {1,2}.
Test: within each bucket mu, does the rule give distinct good orbits (respecting capacity)?
"""
import sys
from itertools import combinations
sys.path.insert(0, '.')
from orbit_2133 import forests_of, cls_of, acyclic

GOOD_S = {('uv', 'vw'): 1, ('vw', 'uv'): 1, ('uv', 'uw'): 1, ('uw', 'uv'): 1,
          ('vw', 'uw'): 1, ('uw', 'vw'): 1, ('1', 'uw'): 1, ('uw', '1'): 1, ('uw', 'uw'): 2}


def canon_transfer(n, E, F, G, u, v, w, maxk=2):
    c1 = cls_of(n, E, F, u, v, w)
    best = None
    for k in range(1, maxk + 1):
        for A in combinations(sorted(G), k):
            A = frozenset(A)
            if not acyclic(n, E, F | A):
                continue
            G2 = G - A
            cA = cls_of(n, E, F | A, u, v, w)
            cB = cls_of(n, E, G2, u, v, w)
            if GOOD_S.get((cA, cB), 0):
                best = A
                break
        if best is not None:
            break
    return best


def run(name, n, E, u, v, w):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    ones = [F for F in Fs if cls[F] == '1']
    fives = [F for F in Fs if cls[F] == '5']
    # buckets
    buckets = {}
    for F in ones:
        for G in fives:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
    coll = 0
    noA = 0
    tot = 0
    for mu, lst in buckets.items():
        used = {}
        for (F, G) in lst:
            tot += 1
            A = canon_transfer(n, E, F, G, u, v, w)
            if A is None:
                noA += 1
                continue
            F2 = F | A
            G2 = G - A
            cpair = tuple(sorted([cls_of(n, E, F2, u, v, w), cls_of(n, E, G2, u, v, w)]))
            used[cpair] = used.get(cpair, 0) + 1
        for cpair, cnt in used.items():
            cap = 2 if cpair == ('uw', 'uw') else 1
            if cnt > cap:
                coll += 1
    print(f'{name}: bad={tot} buckets={len(buckets)} no-transfer={noA} capacity-violations={coll}')


if __name__ == '__main__':
    graphs = {
        'C3': (3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2)),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2)),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'diamond': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'Petersen': (10, [(i, (i + 1) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)] +
                     [(5 + i, 5 + (i + 2) % 5) for i in range(5)], (0, 1, 6)),
    }
    for nm, (n, E, tr) in graphs.items():
        if n <= 6 or nm == 'Petersen':
            run(nm, n, E, *tr)
