# -*- coding: utf-8 -*-
"""Adversarial search against 'width-2 sufficiency' on pure star graphs with
denser / larger parameters.  Reuses the width-2 matcher of star_injection2.
"""
import json
import os
import random
from collections import defaultdict

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from star_injection import forest_classes, A_SET, B_SET
from star_injection2 import neighbours


def main():
    rng = random.Random(20261119)
    rep = {'cases': []}
    for case in range(40):
        n_nt = rng.randint(3, 5)
        pure = [tuple(rng.randint(0, 2) for _ in range(3))
                for _ in range(n_nt)]
        poss = [(i, j) for i in range(n_nt) for j in range(i+1, n_nt)]
        ne = rng.randint(2, min(5, len(poss)))
        nt_edges = rng.sample(poss, ne)
        edges = []
        for v in range(n_nt):
            for term, k in enumerate(pure[v]):
                for _ in range(k):
                    edges.append((3+v, term))
        for x, y in nt_edges:
            edges.append((3+x, 3+y))
        m = len(edges)
        if m > 12:
            continue
        FC = forest_classes(edges, 3+n_nt)
        FL = list(FC.items())
        goods, bads = defaultdict(list), defaultdict(list)
        for F, cf in FL:
            for G, cg in FL:
                key = tuple((1 if i in F else 0)+(1 if i in G else 0)
                            for i in range(m))
                if cf in A_SET and cg in B_SET:
                    goods[key].append((F, G))
                if cf == 0:
                    bads[key].append((F, G))
        tot_bad = cov1 = cov2 = 0
        for key, bl in bads.items():
            gl = goods.get(key, [])
            if not bl or not gl:
                continue
            tot_bad += len(bl)
            gidx = {fg: i for i, fg in enumerate(gl)}
            rows, cols = [], []
            nbr = {}
            for bi, (F, G) in enumerate(bl):
                n1 = neighbours(F, G, FC)
                nbr[bi] = n1
                for img in n1:
                    if img in gidx:
                        rows.append(bi)
                        cols.append(gidx[img])
            mat = csr_matrix((np.ones(len(rows), dtype=np.int8),
                              (rows, cols)), shape=(len(bl), len(gl)))
            mt = maximum_bipartite_matching(mat, perm_type='column')
            c1 = int((mt >= 0).sum())
            cov1 += c1
            if c1 == len(bl):
                cov2 += c1
                continue
            r2, c2 = list(rows), list(cols)
            for bi, (F, G) in enumerate(bl):
                if mt[bi] >= 0:
                    continue
                for u in nbr[bi]:
                    for v in neighbours(u[0], u[1], FC):
                        if v in gidx:
                            r2.append(bi)
                            c2.append(gidx[v])
            mat2 = csr_matrix((np.ones(len(r2), dtype=np.int8),
                               (r2, c2)), shape=(len(bl), len(gl)))
            cov2 += int((maximum_bipartite_matching(
                mat2, perm_type='column') >= 0).sum())
        rep['cases'].append({'case': case, 'm': m, 'n_nt': n_nt, 'ne': ne,
                             'bad': tot_bad, 'w1': cov1, 'w2': cov2,
                             'defect1': tot_bad-cov1,
                             'defect2': tot_bad-cov2})
        print('case', case, 'n', n_nt, 'ne', ne, 'm', m, 'bad', tot_bad,
              'd1', tot_bad-cov1, 'd2', tot_bad-cov2, flush=True)
    rep['summary'] = {
        'cases': len(rep['cases']),
        'total_bad': sum(x['bad'] for x in rep['cases']),
        'width1_defect': sum(x['defect1'] for x in rep['cases']),
        'width2_defect': sum(x['defect2'] for x in rep['cases']),
        'width2_all_closed': all(x['defect2'] == 0 for x in rep['cases']),
    }
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'star_injection3.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
