# -*- coding: utf-8 -*-
"""FINAL: explicit injection for the EXACT algebraic expansion
    T_c = a*b + a*c + b*c + c^2 + c*n - n*e
on the edge-level monomial ring (base-3 exponent codes).
Negative pairs: (cl F = n, cl G = e)  [the term n*e].
Positive pairs: (a,b),(a,c),(b,c),(c,c),(c,n)  [terms ab,ac,bc,c^2,cn].
Move one Steiner-tree edge of G to F (preserves F+G = alpha).
A zero-collision covering rule = explicit bijective proof of T_c >= 0.
"""
import json
import os
import random
from collections import defaultdict

from edge_level_mtp import forest_classes

POS_CELLS = {(1, 2), (1, 3), (2, 3), (3, 3), (3, 0)}


def steiner_edges(G, edges, nv):
    """edges of the minimal subtree of forest G connecting terminals 0,1,2."""
    # take union of the three pairwise paths
    adj = defaultdict(list)
    for i in G:
        u, v = edges[i]
        adj[u].append((v, i))
        adj[v].append((u, i))
    chosen = set()

    def path(src, dst):
        stack = [(src, [])]
        seen = {src}
        while stack:
            x, pth = stack.pop()
            if x == dst:
                return pth
            for y, i in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append((y, pth+[i]))
        return []
    for s, d in ((0, 1), (0, 2), (1, 2)):
        chosen.update(path(s, d))
    return chosen


def main():
    rng = random.Random(20261207)
    rep = {'checked': 0, 'buckets': 0, 'neg': 0,
           'covered': 0, 'collisions': 0, 'failing': []}
    for case in range(80):
        n = rng.randint(2, 4)
        pure = [tuple(rng.randint(0, 2) for _ in range(3))
                for _ in range(n)]
        poss = [(i, j) for i in range(n) for j in range(i+1, n)]
        ne = rng.randint(0, min(3, len(poss)))
        U = rng.sample(poss, ne)
        edges = []
        for v in range(n):
            for term, k in enumerate(pure[v]):
                for _ in range(k):
                    edges.append((3+v, term))
        for x, y in U:
            edges.append((3+x, 3+y))
        m = len(edges)
        if m > 11:
            continue
        pw = [3**i for i in range(m)]
        cl = forest_classes(edges)
        FL = []
        for cls, d in enumerate(cl):
            for code in d:
                # decode code into edge set: code digits are 1 (forest edges)
                F = frozenset()
                c = code
                for i in range(m):
                    if c % 3 == 1:
                        F |= {i}
                    c //= 3
                FL.append((F, cls))
        buckets = defaultdict(lambda: {'neg': [], 'pos': []})
        for F, cf in FL:
            cF = sum(pw[i] for i in F)
            for G, cg in FL:
                cG = sum(pw[i] for i in G)
                key = cF+cG
                if cf == 0 and cg == 4:
                    buckets[key]['neg'].append((F, G))
                elif (cf, cg) in POS_CELLS:
                    buckets[key]['pos'].append((F, G))
        for key, b in buckets.items():
            if not b['neg']:
                continue
            rep['buckets'] += 1
            rep['neg'] += len(b['neg'])
            posset = set(b['pos'])
            used = defaultdict(int)
            for F, G in b['neg']:
                hit = None
                S = steiner_edges(G, edges, 3+n)
                for e in sorted(S-F, reverse=True):
                    F2, G2 = F | {e}, G-{e}
                    if (F2, G2) in posset:
                        hit = (F2, G2)
                        break
                if hit is None:
                    for e in sorted(S-F, reverse=True):
                        F2, G2 = F | {e}, G-{e}
                        # verify forest validity via class dicts
                        c2 = sum(pw[i] for i in F2)
                        d2 = sum(pw[i] for i in G2)
                        # posset already contains only valid forest pairs
                        if (F2, G2) in posset:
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
        print('case', case, 'buckets', rep['buckets'], 'neg', rep['neg'],
              'cov', rep['covered'], 'coll', rep['collisions'], flush=True)
    rep['summary'] = {'cases': rep['checked'], 'buckets': rep['buckets'],
                      'neg_pairs': rep['neg'], 'covered': rep['covered'],
                      'collisions': rep['collisions'],
                      'uncovered': len(rep['failing']),
                      'all_covered_no_collision':
                          rep['covered'] == rep['neg']
                          and rep['collisions'] == 0}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'ne_injection.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
