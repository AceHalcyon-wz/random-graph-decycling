"""R2136 bucket analysis: structure of the canonical-rule collisions and of |A|=2 pairs.

For a graph battery: enumerate bad pairs (F in class 1, G in class 5) of H=G-{e,f},
bucket by multiset mu = F + G (multiset union), collect legal single transfers
    A = {a} subset of G \ F,  F+a forest, class(G-a) in {uv,vw,uw}, (cls(F+a),cls(G-a)) in GOOD
and the canonical image (min |A| then lex). Report the collisions and their anatomy,
plus which arm (u/v/w of the Steiner tree of G) each legal edge belongs to.
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')
from orbit_2133 import forests_of, cls_of, acyclic
from varm_2133 import comp_of, median_arms, path_edges

GOOD_S = {('uv', 'vw'): 1, ('vw', 'uv'): 1, ('uv', 'uw'): 1, ('uw', 'uv'): 1,
          ('vw', 'uw'): 1, ('uw', 'vw'): 1, ('1', 'uw'): 1, ('uw', '1'): 1, ('uw', 'uw'): 2}


def legal_subsets(G, F, maxk):
    pool = sorted(G - F)
    for k in range(1, min(maxk, len(pool)) + 1):
        for A in combinations(pool, k):
            yield frozenset(A)


def good_image(n, E, F, G, A, u, v, w):
    if not acyclic(n, E, F | A):
        return None
    cA = cls_of(n, E, F | A, u, v, w)
    cB = cls_of(n, E, G - A, u, v, w)
    if GOOD_S.get((cA, cB), 0):
        return (cA, cB)
    return None


def analyse(name, n, E, u, v, w, do2=True):
    Fs = forests_of(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    ones = [F for F in Fs if cls[F] == '1']
    fives = [F for F in Fs if cls[F] == '5']
    buckets = {}
    info = {}
    for F in ones:
        cf = comp_of(n, E, F)
        for G in fives:
            mu = tuple(sorted(list(F) + list(G)))
            buckets.setdefault(mu, []).append((F, G))
            md = median_arms(n, E, G, u, v, w)
            m = md[0] if md else None
            arms = md[1] if md else {}
            sing = []
            for A in legal_subsets(G, F, 1):
                e = list(A)[0]
                im = good_image(n, E, F, G, A, u, v, w)
                if im is None:
                    continue
                where = 'none'
                if m is not None:
                    for t in (u, v, w):
                        if e in arms.get(t, []):
                            where = {u: 'u', v: 'v', w: 'w'}[t]
                            break
                sing.append((e, im, where, m == v))
            dbl = []
            if do2 and not sing:
                for A in legal_subsets(G, F, 2):
                    im = good_image(n, E, F, G, A, u, v, w)
                    if im is not None:
                        dbl.append((tuple(sorted(A)), im))
            info[(F, G)] = dict(sing=sing, dbl=dbl, m=m)
    # canonical rule: min |A| then lex
    coll = []
    for mu, lst in buckets.items():
        used = {}
        for (F, G) in lst:
            rec = info[(F, G)]
            A = None
            if rec['sing']:
                A = frozenset({min(x[0] for x in rec['sing'])})
            elif rec['dbl']:
                A = frozenset(min(x[0] for x in rec['dbl']))
            if A is None:
                continue
            F2, G2 = F | A, G - A
            orb = tuple(sorted([tuple(sorted(F2)), tuple(sorted(G2))]))
            used.setdefault(orb, []).append(((F, G), tuple(sorted(A)))
                                            )
        for orb, pres in used.items():
            cpair = tuple(sorted([cls_of(n, E, frozenset(orb[0]), u, v, w),
                                  cls_of(n, E, frozenset(orb[1]), u, v, w)]))
            cap = 2 if cpair == ('uw', 'uw') else 1
            if len(pres) > cap:
                coll.append((mu, orb, cpair, pres))
    print(f'=== {name}: buckets={len(buckets)} bad={len(ones)*len(fives)} collisions={len(coll)}')
    for mu, orb, cpair, pres in coll:
        print(f'  mu={[E[i] for i in mu]} cap-cell={cpair} overflow={len(pres)-cap}')
        for (F, G), A in pres:
            rec = info[(F, G)]
            print(f'     F={[E[i] for i in F]}  G={[E[i] for i in G]}  A={[E[i] for i in A]}'
                  f'  m=v:{rec["m"]==v} singles={[(E[i], im, wh) for i, im, wh, _ in rec["sing"]]}')
        Fp, Gp = frozenset(orb[0]), frozenset(orb[1])
        print(f'     image classes: {cls_of(n, E, Fp, u, v, w)}, {cls_of(n, E, Gp, u, v, w)}')
    # |A|=2 anatomy
    n2 = [(FG, r['dbl']) for FG, r in info.items() if not r['sing']]
    print(f'  pairs needing |A|=2: {len(n2)}')
    for FG, dbl in n2[:12]:
        F, G = FG
        print(f'     F={[E[i] for i in F]} G={[E[i] for i in G]} dbl={[( [E[i] for i in A], im) for A,im in dbl]}')
    # arm tally of single moves
    tally = {}
    for FG, r in info.items():
        for e, im, wh, mv in r['sing']:
            k = ('m=v' if mv else 'm!=v', wh, im)
            tally[k] = tally.get(k, 0) + 1
    print('  arm/class tally (top):', sorted(tally.items(), key=lambda z: -z[1])[:8])


if __name__ == '__main__':
    graphs = {
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        analyse(nm, n, E, *tr)
