# -*- coding: utf-8 -*-
"""Width-2 repair of the width-1 failures on pure star graphs (R2315-A
scheme): for every unmatched bad pair, add all images reachable by two
edge-moves, then recompute the bucket-wise maximum matching.
"""
import json
import os
import random
from collections import defaultdict

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from star_injection import forest_classes, A_SET, B_SET


def neighbours(F, G, FC):
    """All forest pairs (F',G') with the same mu reachable in one move."""
    out = {(F, G), (G, F)}
    for e in G-F:
        F2, G2 = F | {e}, G-{e}
        if F2 in FC and G2 in FC:
            out.add((F2, G2))
    for e in F-G:
        F2, G2 = F-{e}, G | {e}
        if F2 in FC and G2 in FC:
            out.add((F2, G2))
    return out


def main():
    rng = random.Random(20261118)
    rep = {'cases': []}
    for case in range(90):
        n_nt = rng.randint(2, 4)
        pure = [tuple(rng.randint(0, 2) for _ in range(3))
                for _ in range(n_nt)]
        poss = [(i, j) for i in range(n_nt) for j in range(i+1, n_nt)]
        ne = rng.randint(1, min(4, len(poss)))
        nt_edges = rng.sample(poss, ne)
        edges = []
        for v in range(n_nt):
            for term, k in enumerate(pure[v]):
                for _ in range(k):
                    edges.append((3+v, term))
        for x, y in nt_edges:
            edges.append((3+x, 3+y))
        m = len(edges)
        if m > 10:
            continue
        FC = forest_classes(edges, 3+n_nt)
        FL = list(FC.items())
        goods = defaultdict(list)
        bads = defaultdict(list)
        for F, cf in FL:
            for G, cg in FL:
                key = tuple((1 if i in F else 0)+(1 if i in G else 0)
                            for i in range(m))
                if cf in A_SET and cg in B_SET:
                    goods[key].append((F, G))
                if cf == 0:
                    bads[key].append((F, G))
        tot_bad = cov1 = cov2 = fail1 = fail2 = 0
        for key, bl in bads.items():
            gl = goods.get(key, [])
            if not bl or not gl:
                continue
            tot_bad += len(bl)
            gidx = {fg: i for i, fg in enumerate(gl)}
            rows, cols = [], []
            nbr_cache = {}
            for bi, (F, G) in enumerate(bl):
                n1 = neighbours(F, G, FC)
                nbr_cache[bi] = n1
                for img in n1:
                    if img in gidx:
                        rows.append(bi)
                        cols.append(gidx[img])
            mat = csr_matrix((np.ones(len(rows), dtype=np.int8),
                              (rows, cols)), shape=(len(bl), len(gl)))
            mt = maximum_bipartite_matching(mat, perm_type='column')
            c1 = int((mt >= 0).sum())
            cov1 += c1
            fail1 += max(0, len(bl)-c1)
            if c1 == len(bl):
                cov2 += c1
                continue
            # two-step edges only for unmatched bad pairs
            rows2, cols2 = list(rows), list(cols)
            for bi, (F, G) in enumerate(bl):
                if mt[bi] >= 0:
                    continue
                for u in nbr_cache[bi]:
                    for v in neighbours(u[0], u[1], FC):
                        if v in gidx:
                            rows2.append(bi)
                            cols2.append(gidx[v])
            mat2 = csr_matrix((np.ones(len(rows2), dtype=np.int8),
                               (rows2, cols2)), shape=(len(bl), len(gl)))
            mt2 = maximum_bipartite_matching(mat2, perm_type='column')
            c2 = int((mt2 >= 0).sum())
            cov2 += c2
            fail2 += max(0, len(bl)-c2)
        rep['cases'].append({'case': case, 'm': m, 'bad': tot_bad,
                             'cov_width1': cov1, 'cov_width2': cov2,
                             'defect_width1': fail1,
                             'defect_width2': fail2})
        print('case', case, 'm', m, 'bad', tot_bad, 'w1', cov1,
              'w2', cov2, 'd1', fail1, 'd2', fail2, flush=True)
    rep['summary'] = {
        'cases': len(rep['cases']),
        'total_bad': sum(x['bad'] for x in rep['cases']),
        'width1_covered': sum(x['cov_width1'] for x in rep['cases']),
        'width2_covered': sum(x['cov_width2'] for x in rep['cases']),
        'width1_defect': sum(x['defect_width1'] for x in rep['cases']),
        'width2_defect': sum(x['defect_width2'] for x in rep['cases']),
        'width2_all_cases_closed': all(x['defect_width2'] == 0
                                       for x in rep['cases']),
    }
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'star_injection2.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
