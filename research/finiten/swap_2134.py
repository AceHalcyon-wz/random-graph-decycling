"""R2134 corrected transfers: A must be a subset of G minus F (multiset-preserving swaps).

Recomputes, with the legality condition A & F == empty:
 (1) existence of a good transfer with |A| <= 2 for every bad pair;
 (2) canonical rule (min |A|, lex) orbit-level collision count;
 (3) v-arm lemma (crossing edges are automatically in G minus F);
 (4) v-locked pairs: can any A (<=2) reach class(G-A)=uw with F u A acyclic? (should be NO now)
 (5) v-locked pairs: rescued by u-arm / w-arm single crossing edges with merge type uv/uw (resp vw/uw).
"""
import sys
from itertools import combinations
sys.path.insert(0, '.')
from orbit_2133 import forests_of, cls_of, acyclic
from varm_2133 import comp_of, median_arms

GOOD_S = {('uv', 'vw'): 1, ('vw', 'uv'): 1, ('uv', 'uw'): 1, ('uw', 'uv'): 1,
          ('vw', 'uw'): 1, ('uw', 'vw'): 1, ('1', 'uw'): 1, ('uw', '1'): 1, ('uw', 'uw'): 2}


def legal_subsets(G, F, maxk):
    pool = sorted(G - F)
    for k in range(1, min(maxk, len(pool)) + 1):
        for A in combinations(pool, k):
            yield frozenset(A)


def run(name, n, E, u, v, w, maxk=2):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    ones = [F for F in Fs if cls[F] == '1']
    fives = [F for F in Fs if cls[F] == '5']
    buckets = {}
    st = {'bad': 0, 'ex1': 0, 'ex2': 0, 'none': 0, 'mv': 0, 'vok': 0, 'vlock': 0,
          'uwreach': 0, 'uok': 0, 'wok': 0, 'vn': 0}
    for F in ones:
        cf = comp_of(n, E, F)
        for G in fives:
            st['bad'] += 1
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
            # existence scan
            found = None
            for A in legal_subsets(G, F, maxk):
                if not acyclic(n, E, F | A):
                    continue
                cA = cls_of(n, E, F | A, u, v, w)
                cB = cls_of(n, E, G - A, u, v, w)
                if GOOD_S.get((cA, cB), 0):
                    found = A
                    break
            if found is None:
                st['none'] += 1
            elif len(found) == 1:
                st['ex1'] += 1
            else:
                st['ex2'] += 1
            # arm analysis
            md = median_arms(n, E, G, u, v, w)
            if md is None:
                continue
            m, arms = md
            if m == v:
                st['mv'] += 1
                continue
            vcross = [i for i in arms[v] if cf[E[i][0]] != cf[E[i][1]]]
            if vcross:
                st['vok'] += 1
                continue
            st['vlock'] += 1
            armv = set(arms[v])
            hit = False
            for A in legal_subsets(G, F, maxk):
                if not (A & armv):
                    continue
                if cls_of(n, E, G - A, u, v, w) != 'uw':
                    continue
                if acyclic(n, E, F | A):
                    hit = True
                    break
            if hit:
                st['uwreach'] += 1
            uo = any(cls_of(n, E, F | {e}, u, v, w) in ('uv', 'uw')
                     for e in arms[u] if cf[E[e][0]] != cf[E[e][1]])
            wo = any(cls_of(n, E, F | {e}, u, v, w) in ('vw', 'uw')
                     for e in arms[w] if cf[E[e][0]] != cf[E[e][1]])
            st['uok'] += 1 if uo else 0
            st['wok'] += 1 if wo else 0
            st['vn'] += 0 if (uo or wo) else 1
    # canonical rule injection test
    coll = 0
    worst = 0
    for mu, lst in buckets.items():
        used = {}
        for (F, G) in lst:
            A = None
            for B in legal_subsets(G, F, maxk):
                if not acyclic(n, E, F | B):
                    continue
                if GOOD_S.get((cls_of(n, E, F | B, u, v, w), cls_of(n, E, G - B, u, v, w)), 0):
                    A = B
                    break
            if A is None:
                continue
            F2, G2 = F | A, G - A
            orb = tuple(sorted([tuple(sorted(F2)), tuple(sorted(G2))]))
            used[orb] = used.get(orb, 0) + 1
        for orb, cnt in used.items():
            cpair = tuple(sorted(cls[F] for F in [frozenset(orb[0]), frozenset(orb[1])]))
            cap = 2 if cpair == ('uw', 'uw') else 1
            if cnt > cap:
                coll += 1
                worst = max(worst, cnt - cap)
    print(f'{name}: bad={st["bad"]} exist1={st["ex1"]} exist2={st["ex2"]} none={st["none"]} | '
          f'm=v={st["mv"]} v-arm-ok={st["vok"]} v-locked={st["vlock"]} uw-reachable={st["uwreach"]} '
          f'u-arm={st["uok"]} w-arm={st["wok"]} neither={st["vn"]} | canon-collisions={coll}(worst {worst})')


if __name__ == '__main__':
    graphs = {
        'C3': (3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2)),
        'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2)),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'diamond': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
        'K4': (4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'P5c': (5, [(0, 1), (1, 2), (2, 3), (3, 4), (0, 2)], (0, 1, 4)),
        'theta222': (4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
