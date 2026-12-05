"""R2136 rule test: terminal-anchored canonical selection.

Candidate rules (all only among LEGAL single moves, A subset of G\\F, F+A acyclic, cell good):
 R0  min edge index (current canonical rule)
 R1  max edge index
 R2  terminal-anchored: if m != v prefer a v-arm edge incident to v, else prefer a
     u-arm edge incident to u, else a w-arm edge incident to w, else fall back to min index
 R3  arm-anchored: prefer an arm edge incident to its terminal (v, then u, then w), else min
Count per bucket: images (keyed by unordered orbit) with capacity by cell weight; report collisions.
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')
from orbit_2133 import forests_of, cls_of, acyclic
from varm_2133 import comp_of, median_arms

GOOD_S = {('uv', 'vw'): 1, ('vw', 'uv'): 1, ('uv', 'uw'): 1, ('uw', 'uv'): 1,
          ('vw', 'uw'): 1, ('uw', 'vw'): 1, ('1', 'uw'): 1, ('uw', '1'): 1, ('uw', 'uw'): 2}


def legals(n, E, F, G, u, v, w, maxk=2):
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


def pick(rule, n, E, F, G, u, v, w, m, arms):
    L = legals(n, E, F, G, u, v, w, 2)
    if not L:
        return None
    key = lambda t: (len(t[0]), tuple(sorted(t[0])))
    if rule == 'min':
        return min(L, key=key)[0]
    if rule == 'max':
        return max(L, key=key)[0]
    tgt_order = []
    if m is not None:
        if m != v:
            tgt_order.append(v)
        tgt_order += [u, w]
        for t in tgt_order:
            cand = [e for (e, _) in L if len(e) == 1 and list(e)[0] in arms.get(t, [])
                    and t in E[list(e)[0]]]
            if cand:
                return min(cand, key=lambda e: tuple(sorted(e)))
    return min(L, key=key)[0]


def run(name, n, E, u, v, w, rules=('min', 'max', 'anchor')):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    ones = [F for F in Fs if cls[F] == '1']
    fives = [F for F in Fs if cls[F] == '5']
    buckets = {}
    cache = {}
    for F in ones:
        for G in fives:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
            cache[(F, G)] = median_arms(n, E, G, u, v, w)
    res = {}
    for rule in rules:
        coll = 0
        worst = 0
        nomove = 0
        for mu, lst in buckets.items():
            used = {}
            for (F, G) in lst:
                md = cache[(F, G)]
                m, arms = (md if md else (None, {}))
                e = pick(rule, n, E, F, G, u, v, w, m, arms)
                if e is None:
                    nomove += 1
                    continue
                F2, G2 = F | e, G - e
                orb = tuple(sorted([tuple(sorted(F2)), tuple(sorted(G2))]))
                used[orb] = used.get(orb, 0) + 1
            for orb, cnt in used.items():
                cpair = tuple(sorted([cls_of(n, E, frozenset(orb[0]), u, v, w),
                                      cls_of(n, E, frozenset(orb[1]), u, v, w)]))
                cap = 2 if cpair == ('uw', 'uw') else 1
                if cnt > cap:
                    coll += 1
                    worst = max(worst, cnt - cap)
        res[rule] = (coll, worst, nomove)
    print(f'{name}: ' + '  '.join(f'{k}: coll={v[0]}(worst {v[1]}) nomove={v[2]}'
                                  for k, v in res.items()))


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
