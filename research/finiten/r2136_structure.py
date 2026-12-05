"""R2136 structural scan:
 (a) does a bad pair exist whose set of legal single moves is unique, and whose swap
     partner (F-e2+e1, G-e1+e2) is bad with a unique legal move e2?  (rule-independent obstruction)
 (b) anatomy of the |A|=2 moves: are the two moved edges always a 2-star (share a vertex)?
 (c) verify: in every canonical collision the swap partner has an alternative legal move.
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')
from orbit_2133 import forests_of, cls_of, acyclic
from varm_2133 import comp_of

GOOD_S = {('uv', 'vw'): 1, ('vw', 'uv'): 1, ('uv', 'uw'): 1, ('uw', 'uv'): 1,
          ('vw', 'uw'): 1, ('uw', 'vw'): 1, ('1', 'uw'): 1, ('uw', '1'): 1, ('uw', 'uw'): 2}


def legals(n, E, F, G, u, v, w, maxk=1):
    out = []
    for k in range(1, maxk + 1):
        for A in combinations(sorted(G - F), k):
            A = frozenset(A)
            if not acyclic(n, E, F | A):
                continue
            cA = cls_of(n, E, F | A, u, v, w)
            cB = cls_of(n, E, G - A, u, v, w)
            if GOOD_S.get((cA, cB), 0):
                out.append((A, (cA, cB)))
    return out


def two_star(E, A):
    """True iff the edges of A (size>=2) share a common vertex."""
    common = set(E[list(A)[0]])
    for i in A:
        common &= set(E[i])
    return bool(common)


def run(name, n, E, u, v, w):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    ones = [F for F in Fs if cls[F] == '1']
    fives = [F for F in Fs if cls[F] == '5']
    uniq = 0
    uniq_pair_both = []
    both_bad_swap = 0
    two_size = []
    for F in ones:
        for G in fives:
            L = legals(n, E, F, G, u, v, w, 1)
            if len(L) != 1:
                continue
            uniq += 1
            e1 = list(L[0][0])[0]
            # swap partners: e2 in F \ G
            for e2 in (F - G):
                F2 = frozenset((F - {e2}) | {e1})
                G2 = frozenset((G - {e1}) | {e2})
                if not acyclic(n, E, F2) or not acyclic(n, E, G2):
                    continue
                if cls_of(n, E, F2, u, v, w) != '1' or cls_of(n, E, G2, u, v, w) != '5':
                    continue
                both_bad_swap += 1
                L2 = legals(n, E, F2, G2, u, v, w, 1)
                if len(L2) == 1 and list(L2[0][0])[0] == e2:
                    uniq_pair_both.append((sorted(F), sorted(G), e1, e2, sorted(F2), sorted(G2)))
    # |A|=2 anatomy
    for F in ones:
        for G in fives:
            if legals(n, E, F, G, u, v, w, 1):
                continue
            for A in combinations(sorted(G - F), 2):
                A = frozenset(A)
                if not acyclic(n, E, F | A):
                    continue
                cA = cls_of(n, E, F | A, u, v, w)
                cB = cls_of(n, E, G - A, u, v, w)
                if GOOD_S.get((cA, cB), 0):
                    two_size.append((sorted(F), sorted(G), sorted(A), two_star(E, A), (cA, cB)))
    print(f'=== {name}: bad={len(ones)*len(fives)} unique-move pairs={uniq} '
          f'bad-swap-cases={both_bad_swap} both-unique={len(uniq_pair_both)} '
          f'|A|=2 pairs={len(two_size)} two-star={sum(1 for t in two_size if t[3])}/{len(two_size)}')
    for t in uniq_pair_both[:4]:
        print('   BOTH-UNIQUE', [E[i] for i in t[0]], [E[i] for i in t[1]], '->', E[t[2]], E[t[3]],
              [E[i] for i in t[4]], [E[i] for i in t[5]])
    for t in two_size[:10]:
        print('   |A|=2:', [E[i] for i in t[0]], [E[i] for i in t[1]], 'A=', [E[i] for i in t[2]],
              '2star=', t[3], t[4])


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'C7': (7, [(i, (i + 1) % 7) for i in range(7)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
