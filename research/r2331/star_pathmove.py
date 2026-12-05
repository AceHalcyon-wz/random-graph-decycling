# -*- coding: utf-8 -*-
"""DECISIVE: construct an EXPLICIT injection from bad pairs (cl F = 1,
cl G not in B) to good pairs (cl F in A, cl G in B) on pure star graphs by
moving the WHOLE 1-2 path of G to F (or a last-crossing edge/prefix), and
test single-valuedness / injectivity / full coverage bucket-wise.

A zero-collision, fully-covering rule would be an explicit bijection proof of
MTP_star, hence K, hence the (L) half of P1a.
"""
import json
import os
import random
from collections import defaultdict

from star_injection import forest_classes, A_SET, B_SET


def path_in_forest(G, src, dst, edges, nv):
    """unique path between src,dst in forest G (edge-index set), or None."""
    adj = defaultdict(list)
    for i in G:
        u, v = edges[i]
        adj[u].append((v, i))
        adj[v].append((u, i))
    stack = [(src, frozenset())]
    seen = {src}
    while stack:
        x, path = stack.pop()
        if x == dst:
            return path
        for y, i in adj[x]:
            if y not in seen:
                seen.add(y)
                stack.append((y, path | {i}))
    return None


def make_edges(pure, U, n):
    edges = []
    for v in range(n):
        for term, k in enumerate(pure[v]):
            for _ in range(k):
                edges.append((3+v, term))
    for x, y in U:
        edges.append((3+x, 3+y))
    return edges


def candidates(F, G, P, FC, edges):
    """generate (F',G') images from the path P, ordered by rule."""
    out = []
    move = frozenset(i for i in P if i not in F)  # only G\F edges
    if move:
        F2, G2 = F | move, G - move
        if F2 in FC and G2 in FC:
            out.append((F2, G2))
    # last-crossing: single edge of P with largest index not in F
    for e in sorted([i for i in P if i not in F], reverse=True):
        F2, G2 = F | {e}, G-{e}
        if F2 in FC and G2 in FC:
            out.append((F2, G2))
    # prefix of P (from src side)
    ordered = sorted(P)
    for k in range(1, len(ordered)+1):
        mv = frozenset(ordered[:k]) & (G-F)
        if not mv:
            continue
        F2, G2 = F | mv, G-mv
        if F2 in FC and G2 in FC:
            out.append((F2, G2))
    return out


def main():
    rng = random.Random(20261201)
    rep = {'cases': []}
    for case in range(50):
        n = rng.randint(2, 4)
        pure = [tuple(rng.randint(0, 2) for _ in range(3))
                for _ in range(n)]
        poss = [(i, j) for i in range(n) for j in range(i+1, n)]
        ne = rng.randint(1, min(3, len(poss)))
        U = rng.sample(poss, ne)
        edges = make_edges(pure, U, n)
        m = len(edges)
        if m > 11:
            continue
        FC = forest_classes(edges, 3+n)
        FL = list(FC.items())
        goods, bads = defaultdict(set), defaultdict(list)
        for F, cf in FL:
            for G, cg in FL:
                key = tuple((1 if i in F else 0)+(1 if i in G else 0)
                            for i in range(m))
                if cf in A_SET and cg in B_SET:
                    goods[key].add((F, G))
                if cf == 0 and cg not in B_SET:
                    bads[key].append((F, G))
        tot_bad = tot_cov = tot_coll = 0
        used = defaultdict(int)
        for key, bl in bads.items():
            gl = goods.get(key, set())
            if not bl or not gl:
                continue
            tot_bad += len(bl)
            for (F, G) in bl:
                P = path_in_forest(G, 1, 2, edges, 3+n)
                if P is None:
                    continue
                imgs = candidates(F, G, P, FC, edges)
                hit = None
                for cand in imgs:
                    if cand in gl and FC[cand[0]] in A_SET \
                            and FC[cand[1]] in B_SET:
                        hit = cand
                        break
                if hit is not None:
                    tot_cov += 1
                    used[(key, hit)] += 1
        tot_coll = sum(v-1 for v in used.values() if v > 1)
        rep['cases'].append({'case': case, 'm': m, 'n': n, 'ne': ne,
                             'bad': tot_bad, 'covered': tot_cov,
                             'collisions': tot_coll})
        print('case', case, 'm', m, 'bad', tot_bad, 'cov', tot_cov,
              'coll', tot_coll, flush=True)
    rep['summary'] = {
        'cases': len(rep['cases']),
        'total_bad': sum(x['bad'] for x in rep['cases']),
        'total_covered_by_rule': sum(x['covered'] for x in rep['cases']),
        'total_collisions': sum(x['collisions'] for x in rep['cases']),
        'all_covered_no_collision': all(
            x['covered'] == x['bad'] and x['collisions'] == 0
            for x in rep['cases']),
    }
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'star_pathmove.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
