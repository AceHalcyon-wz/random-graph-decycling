"""R2133 experiment: for every bad pair (F in class 1, G in class 5) with F u G = mu,
search for a subset A' of G with F u A' a forest and (class(F u A'), class(G - A')) a good pair.
Reports: existence rate, minimal |A'|, and whether a canonical quotient-arm rule works.
"""
import sys
from itertools import combinations, product
sys.path.insert(0, '.')
from orbit_2133 import forests_of, cls_of, acyclic

GOOD_S = {('uv', 'vw'): 1, ('vw', 'uv'): 1, ('uv', 'uw'): 1, ('uw', 'uv'): 1,
          ('vw', 'uw'): 1, ('uw', 'vw'): 1, ('1', 'uw'): 1, ('uw', '1'): 1, ('uw', 'uw'): 2}


def good_weight(a, b):
    return GOOD_S.get((a, b), 0)


def subsets_bounded(S, maxk):
    S = list(S)
    for k in range(0, min(maxk, len(S)) + 1):
        for c in combinations(S, k):
            yield frozenset(c)


def scan(name, n, E, u, v, w, maxk=3):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    ones = [F for F in Fs if cls[F] == '1']
    fives = [F for F in Fs if cls[F] == '5']
    tot = 0
    found = 0
    minw = {}
    examples_fail = []
    for F in ones:
        for G in fives:
            tot += 1
            best = None
            for A in subsets_bounded(G, maxk):
                if not acyclic(n, E, F | A):
                    continue
                G2 = G - A
                if not acyclic(n, E, G2):
                    continue  # always true (subset of a forest)
                wt = good_weight(cls_of(n, E, F | A, u, v, w), cls_of(n, E, G2, u, v, w))
                if wt:
                    best = (len(A), wt)
                    break
            if best:
                found += 1
                minw[best[0]] = minw.get(best[0], 0) + 1
            else:
                if len(examples_fail) < 3:
                    examples_fail.append((sorted(F), sorted(G)))
    print(f'{name}: bad pairs={tot} solved(<= {maxk} edges)={found}  minwidth hist={minw}  fails={examples_fail}')


if __name__ == '__main__':
    graphs = {
        'C3': (3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2)),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2)),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'diamond': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'theta222': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        scan(nm, n, E, *tr, maxk=3)
