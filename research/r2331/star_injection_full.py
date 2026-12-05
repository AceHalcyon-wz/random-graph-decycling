# -*- coding: utf-8 -*-
"""Bucket-wise matching with the DETERMINISTIC whole-path move family plus
structured fallbacks.  If every bad pair can be matched to a good pair with
these rules on all tested pure star graphs, we have a combinatorial
injection certificate for MTP_star (and can then try to make it explicit).
"""
import json
import os
import random
from collections import defaultdict

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from star_injection import forest_classes, A_SET, B_SET
from star_pathmove import path_in_forest, make_edges


def image_set(F, G, FC, edges, m, nv, goods_set):
    """All good-pair images reachable by structured path moves."""
    out = set()
    for cand in ((F, G), (G, F)):
        if cand in goods_set:
            out.add(cand)
    # whole paths between terminal pairs in G
    for src, dst in ((0, 1), (1, 2), (0, 2)):
        P = path_in_forest(G, src, dst, edges, nv)
        if P is None:
            continue
        mv = frozenset(i for i in P if i not in F)
        subsets = [mv]
        ordered = sorted(mv)
        for k in range(1, len(ordered)+1):
            subsets.append(frozenset(ordered[:k]))
            subsets.append(frozenset(ordered[-k:]))
        for sub in subsets:
            if not sub:
                continue
            F2, G2 = F | sub, G-sub
            if F2 in FC and G2 in FC and (F2, G2) in goods_set:
                out.add((F2, G2))
    # single-edge moves
    for e in G-F:
        F2, G2 = F | {e}, G-{e}
        if F2 in FC and G2 in FC and (F2, G2) in goods_set:
            out.add((F2, G2))
    for e in F-G:
        F2, G2 = F-{e}, G | {e}
        if F2 in FC and G2 in FC and (F2, G2) in goods_set:
            out.add((F2, G2))
    return out


def main():
    rng = random.Random(20261202)
    rep = {'cases': []}
    for case in range(60):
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
        tot_bad = tot_cov = fail = 0
        for key, bl in bads.items():
            gl = list(goods.get(key, set()))
            if not bl or not gl:
                continue
            tot_bad += len(bl)
            gidx = {fg: i for i, fg in enumerate(gl)}
            rows, cols = [], []
            for bi, (F, G) in enumerate(bl):
                for img in image_set(F, G, FC, edges, m, 3+n,
                                     goods[key]):
                    rows.append(bi)
                    cols.append(gidx[img])
            mat = csr_matrix((np.ones(len(rows), dtype=np.int8),
                              (rows, cols)), shape=(len(bl), len(gl)))
            cov = int((maximum_bipartite_matching(
                mat, perm_type='column') >= 0).sum())
            tot_cov += cov
            if cov < len(bl):
                fail += len(bl)-cov
        rep['cases'].append({'case': case, 'm': m, 'n': n, 'ne': ne,
                             'bad': tot_bad, 'covered': tot_cov,
                             'defect': fail})
        print('case', case, 'm', m, 'bad', tot_bad, 'cov', tot_cov,
              'defect', fail, flush=True)
    rep['summary'] = {
        'cases': len(rep['cases']),
        'total_bad': sum(x['bad'] for x in rep['cases']),
        'total_covered': sum(x['covered'] for x in rep['cases']),
        'total_defect': sum(x['defect'] for x in rep['cases']),
        'all_cases_closed': all(x['defect'] == 0 for x in rep['cases']),
    }
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'star_injection_full.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
