# -*- coding: utf-8 -*-
"""Width-1 structured injection for the unique bad class on PURE STAR graphs.

[x^mu] T_c = P(mu) - N(mu), with
  P = #{(F,G): cl(F) in A, cl(G) in B, F uplus G = mu},
  N = #{(F,G): cl(F) = 1 (all separated), F uplus G = mu}.
A = {1,b,c}, B = {1,a,c}.  Moves preserving mu and both forests:
  identity, transpose, one edge G->F, one edge F->G.
A perfect bucket-wise matching is a combinatorial certificate for MTP_star.
"""
import json
import os
import random
from collections import defaultdict

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

A_SET = {0, 2, 3}
B_SET = {0, 1, 3}


def forest_classes(edges, nv):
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


def main():
    rng = random.Random(20261117)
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
        tot_bad = tot_cov = fail_buckets = worst = 0
        for key, bl in bads.items():
            gl = goods.get(key, [])
            if not bl:
                continue
            tot_bad += len(bl)
            if not gl:
                fail_buckets += 1
                worst = max(worst, len(bl))
                continue
            gidx = {fg: i for i, fg in enumerate(gl)}
            rows, cols = [], []
            for bi, (F, G) in enumerate(bl):
                imgs = set()
                for cand in ((F, G), (G, F)):
                    if cand in gidx:
                        imgs.add(cand)
                for e in G-F:
                    F2, G2 = F | {e}, G-{e}
                    c2 = FC.get(F2)
                    if c2 is not None and c2 in A_SET and G2 in FC \
                            and FC[G2] in B_SET:
                        imgs.add((F2, G2))
                for e in F-G:
                    F2, G2 = F-{e}, G | {e}
                    c2 = FC.get(G2)
                    if c2 is not None and c2 in B_SET and F2 in FC \
                            and FC[F2] in A_SET:
                        imgs.add((F2, G2))
                for img in imgs:
                    if img in gidx:
                        rows.append(bi)
                        cols.append(gidx[img])
            mat = csr_matrix((np.ones(len(rows), dtype=np.int8),
                              (rows, cols)), shape=(len(bl), len(gl)))
            match = maximum_bipartite_matching(mat, perm_type='column')
            cov = int((match >= 0).sum())
            tot_cov += cov
            if cov < len(bl):
                fail_buckets += 1
                worst = max(worst, len(bl)-cov)
        rep['cases'].append({'case': case, 'm': m, 'bad': tot_bad,
                             'covered': tot_cov, 'fail': fail_buckets,
                             'worst_defect': worst})
        print('case', case, 'm', m, 'bad', tot_bad, 'cov', tot_cov,
              'fail', fail_buckets, flush=True)
    ok = [x for x in rep['cases'] if x['fail'] == 0]
    rep['summary'] = {'cases': len(rep['cases']),
                      'all_width1_matching': len(ok),
                      'total_bad': sum(x['bad'] for x in rep['cases']),
                      'total_covered': sum(x['covered'] for x in rep['cases']),
                      'failing_cases': len(rep['cases'])-len(ok)}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'star_injection.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
