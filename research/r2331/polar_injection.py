# -*- coding: utf-8 -*-
"""The final piece: an EXPLICIT injection for the cross term
    polar(v0,v1) = sum_{F,G} w^{F+G} kappa(cl0 F, cl1 G),
kappa(u,v) = 1[u in A]1[v in B] + 1[v in A]1[u in B]
             - 1[u = n] - 1[v = n],  A={n,b,c}, B={n,a,c}.
Negative cells are (n,e) and (e,n).  On the EDGE-LEVEL ring the monomial
w^{F+G} fixes the full support, so moving one edge of G to F preserves the
monomial AND retains enough information to avoid collisions.

If a deterministic rule covers all negative pairs with no collision, the
cross term is proved >= 0, and induction on U-edges closes T_c >= 0 on all
pure star graphs, hence K, hence (L).
"""
import json
import os
import random
from collections import defaultdict

A_SET = {0, 2, 3}     # n,b,c  (0 not~1)
B_SET = {0, 1, 3}     # n,a,c  (1 not~2)


def kappa(u, v):
    return (1 if u in A_SET else 0)*(1 if v in B_SET else 0) \
        + (1 if v in A_SET else 0)*(1 if u in B_SET else 0) \
        - (1 if u == 0 else 0) - (1 if v == 0 else 0)


def forests(edges, nv):
    """{frozenset(edge indices): class} for all forests of `edges`."""
    m = len(edges)
    out = {}
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i in range(m):
            if not (mask >> i) & 1:
                continue
            u, v = edges[i]
            ru, rv = find(u), find(v)
            if ru == rv:
                ok = False
                break
            par[ru] = rv
        if not ok:
            continue
        r0, r1, r2 = find(0), find(1), find(2)
        if r0 != r1 and r1 != r2 and r0 != r2:
            cl = 0
        elif r0 == r1 and r1 != r2:
            cl = 1
        elif r1 == r2 and r0 != r1:
            cl = 2
        elif r0 == r2 and r0 != r1:
            cl = 3
        else:
            cl = 4
        out[frozenset(i for i in range(m) if (mask >> i) & 1)] = cl
    return out


def code(F, G, m):
    return sum(3**i*((1 if i in F else 0)+(1 if i in G else 0))
               for i in range(m))


def main():
    rng = random.Random(20261205)
    rep = {'checked': 0, 'buckets': 0, 'neg_pairs': 0,
           'covered': 0, 'collisions': 0, 'failing': []}
    for case in range(60):
        n = rng.randint(2, 4)
        pure = [tuple(rng.randint(0, 2) for _ in range(3))
                for _ in range(n)]
        poss = [(i, j) for i in range(n) for j in range(i+1, n)]
        ne = rng.randint(1, min(3, len(poss)))
        U = rng.sample(poss, ne)
        edges = []
        for v in range(n):
            for term, k in enumerate(pure[v]):
                for _ in range(k):
                    edges.append((3+v, term))
        us = len(edges)
        for x, y in U:
            edges.append((3+x, 3+y))
        if len(edges) > 11:
            continue
        h = us + rng.randrange(len(U))
        hu, hv = edges[h]
        lo, hi = min(hu, hv), max(hu, hv)
        e0 = [e for i, e in enumerate(edges) if i != h]
        e1 = []
        for i, (u, v) in enumerate(edges):
            if i == h:
                continue
            u = lo if u == hi else u
            v = lo if v == hi else v
            e1.append((u, v))
        m = len(e0)
        nv = 3+n
        F0 = forests(e0, nv)
        F1 = forests(e1, nv)
        buckets = defaultdict(lambda: {'neg': [], 'pos': set()})
        for F, cf in F0.items():
            for G, cg in F1.items():
                k = kappa(cf, cg)
                if k == 0:
                    continue
                key = code(F, G, m)
                if k < 0:
                    buckets[key]['neg'].append((F, G))
                else:
                    buckets[key]['pos'].add((F, G))
        for key, b in buckets.items():
            if not b['neg']:
                continue
            rep['buckets'] += 1
            rep['neg_pairs'] += len(b['neg'])
            used = defaultdict(int)
            for F, G in b['neg']:
                hit = None
                # deterministic: move one edge of G\F to F, largest index first
                for e in sorted(G-F, reverse=True):
                    F2, G2 = F | {e}, G-{e}
                    if F2 in F0 and G2 in F1 and kappa(F0[F2], F1[G2]) > 0:
                        hit = (F2, G2)
                        break
                if hit is None:
                    # move one edge of F\G to G
                    for e in sorted(F-G, reverse=True):
                        F2, G2 = F-{e}, G | {e}
                        if F2 in F0 and G2 in F1 and kappa(F0[F2], F1[G2]) > 0:
                            hit = (F2, G2)
                            break
                if hit is not None:
                    rep['covered'] += 1
                    used[hit] += 1
                else:
                    rep['failing'].append({'case': case, 'key': key,
                                           'F': str(sorted(F)),
                                           'G': str(sorted(G))})
            rep['collisions'] += sum(v-1 for v in used.values() if v > 1)
        rep['checked'] += 1
        print('case', case, 'buckets', rep['buckets'], 'neg', rep['neg_pairs'],
              'cov', rep['covered'], 'coll', rep['collisions'], flush=True)
    rep['summary'] = {'cases': rep['checked'], 'buckets': rep['buckets'],
                      'neg_pairs': rep['neg_pairs'],
                      'covered': rep['covered'],
                      'collisions': rep['collisions'],
                      'uncovered': len(rep['failing']),
                      'all_covered_no_collision':
                          rep['covered'] == rep['neg_pairs']
                          and rep['collisions'] == 0}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'polar_injection.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
