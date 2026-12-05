"""R2135 experiment: arm-priority canonical transfer and orbit-level injection test.

Rule A (legal moves only, A subset of G minus F):
 1. v-arm (needs m != v): any crossing edge, pick the one closest to v (BFS order from v).
 2. u-arm crossing edges with merge type yielding class(F+e) in {uv,uw}; pick first from u.
 3. w-arm analog with {vw,uw}; pick first from w.
 4. otherwise: |A|=2 legal subsets in lex order, first good.
Report: per graph, orbit-level capacity violations (count by good orbit, capacity S).
"""
import sys
from itertools import combinations
sys.path.insert(0, '.')
from orbit_2133 import forests_of, cls_of, acyclic
from varm_2133 import comp_of, median_arms

GOOD_S = {('uv', 'vw'): 1, ('vw', 'uv'): 1, ('uv', 'uw'): 1, ('uw', 'uv'): 1,
          ('vw', 'uw'): 1, ('uw', 'vw'): 1, ('1', 'uw'): 1, ('uw', '1'): 1, ('uw', 'uw'): 2}


def arms_of(n, E, G, u, v, w):
    return median_arms(n, E, G, u, v, w)


def ordered_from(arm, t):
    """order arm edges by distance from terminal t"""
    return list(arm)


def ruleA(n, E, F, G, u, v, w):
    cf = comp_of(n, E, F)
    md = arms_of(n, E, G, u, v, w)
    if md is None:
        return None
    m, arms = md
    # 1. v-arm
    if m != v:
        for e in arms[v]:
            if cf[E[e][0]] != cf[E[e][1]]:
                if GOOD_S.get((cls_of(n, E, F | {e}, u, v, w), cls_of(n, E, G - {e}, u, v, w)), 0):
                    return frozenset({e})
    # 2/3. u-arm, w-arm
    for t, ok in ((u, ('uv', 'uw')), (w, ('vw', 'uw'))):
        for e in arms[t]:
            if cf[E[e][0]] != cf[E[e][1]]:
                if cls_of(n, E, F | {e}, u, v, w) in ok:
                    if GOOD_S.get((cls_of(n, E, F | {e}, u, v, w), cls_of(n, E, G - {e}, u, v, w)), 0):
                        return frozenset({e})
    # 4. two-edge legal subsets
    pool = sorted(G - F)
    for A in combinations(pool, 2):
        A = frozenset(A)
        if not acyclic(n, E, F | A):
            continue
        if GOOD_S.get((cls_of(n, E, F | A, u, v, w), cls_of(n, E, G - A, u, v, w)), 0):
            return A
    return None


def run(name, n, E, u, v, w):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    ones = [F for F in Fs if cls[F] == '1']
    fives = [F for F in Fs if cls[F] == '5']
    buckets = {}
    miss = 0
    bad = 0
    for F in ones:
        for G in fives:
            bad += 1
            mu = tuple(sorted(list(F) + list(G)))
            A = ruleA(n, E, F, G, u, v, w)
            if A is None:
                miss += 1
                continue
            buckets.setdefault(mu, []).append((F, G, A))
    coll = 0
    worst = 0
    for mu, lst in buckets.items():
        used = {}
        for (F, G, A) in lst:
            F2, G2 = F | A, G - A
            orb = tuple(sorted([tuple(sorted(F2)), tuple(sorted(G2))]))
            used[orb] = used.get(orb, 0) + 1
        for orb, cnt in used.items():
            cpair = tuple(sorted(cls[F] for F in [frozenset(orb[0]), frozenset(orb[1])]))
            cap = 2 if cpair == ('uw', 'uw') else 1
            if cnt > cap:
                coll += 1
                worst = max(worst, cnt - cap)
    print(f'{name}: bad={bad} no-transfer={miss} buckets={len(buckets)} orbit-collisions={coll} worst={worst}')


if __name__ == '__main__':
    graphs = {
        'C3': (3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2)),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2)),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'diamond': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'P5c': (5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 2)], (0, 1, 4)),
        'theta222': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
