# -*- coding: utf-8 -*-
"""R2334-B: slice test.  For an edge h, the x_h^1 slice of T_c is 2*B(v(H-h),v(H/h)).
Test coefficient-wise nonnegativity of every slice, for every edge with <=1 terminal endpoint.
Also test the pure crossed slices [x_h^1 x_g^1] (order-2 cross terms).
"""
import sys, itertools, random, json
import numpy as np
sys.path.insert(0, r'D:\Users\15272\Desktop\AI4MATH\research\r2333')
from mtp_multi import forest_data, Tc_multi, decode

POW3 = [3 ** i for i in range(20)]


def slice_poly(Tc, hs, want=1, m=0):
    """coefficients of prod_{h in hs} x_h^{want}, other digits free.
    returns dict residual-code -> value, where residual code has those digits zeroed."""
    out = {}
    for code, c in Tc.items():
        ok = True
        for h in hs:
            if (code // POW3[h]) % 3 != want:
                ok = False
                break
        if not ok:
            continue
        k = code
        for h in hs:
            k -= want * POW3[h]
        out[k] = out.get(k, 0) + c
    return out


def main():
    rng = random.Random(20261107)
    stat = {'edges': 0, 'neg1': [], 'odd1': 0, 'neg2': [], 'cases': 0}
    tot_edges = 0
    for nv, mmin, mmax, trials in [(5, 5, 8, 60), (6, 6, 9, 80), (7, 7, 10, 60), (8, 8, 11, 30)]:
        alle = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
        triples = [(u, v, w) for u in range(nv) for v in range(nv) for w in range(nv)
                   if len({u, v, w}) == 3 and u < w]
        got = 0
        while got < trials:
            m = rng.randint(mmin, mmax)
            edges = rng.sample(alle, m)
            got += 1
            for (u, v, w) in triples:
                term = {u, v, w}
                Tc, _ = Tc_multi(edges, nv, u, v, w)
                if not Tc:
                    continue
                stat['cases'] += 1
                for h in range(m):
                    if edges[h][0] in term and edges[h][1] in term:
                        continue          # two terminal endpoints: excluded by definition
                    tot_edges += 1
                    sl = slice_poly(Tc, [h], 1)
                    neg = {k: c for k, c in sl.items() if c < 0}
                    odd = [c for c in sl.values() if c % 2 != 0]
                    if neg:
                        stat['neg1'].append({'n': nv, 'edges': edges, 'T': (u, v, w),
                                             'h': h, 'neg': list(neg.items())[:4],
                                             'min': min(sl.values())})
                    if odd:
                        stat['odd1'] += 1
                # order-2 crossed slices (pair of edges, each <=1 terminal endpoint)
                ok_edges = [h for h in range(m)
                            if not (edges[h][0] in term and edges[h][1] in term)]
                for a in range(len(ok_edges)):
                    for b in range(a + 1, len(ok_edges)):
                        h, g = ok_edges[a], ok_edges[b]
                        sl2 = slice_poly(Tc, [h, g], 1)
                        if any(c < 0 for c in sl2.values()):
                            stat['neg2'].append({'n': nv, 'edges': edges, 'T': (u, v, w),
                                                 'hg': (h, g),
                                                 'min': min(sl2.values())})
        print(f'n={nv}: cases {stat["cases"]} edges {tot_edges} neg1 {len(stat["neg1"])} '
              f'odd1 {stat["odd1"]} neg2 {len(stat["neg2"])}', flush=True)
    print('FINAL cases', stat['cases'], 'edges', tot_edges,
          'neg1', len(stat['neg1']), 'odd1', stat['odd1'], 'neg2', len(stat['neg2']))
    with open(r'D:\Users\15272\Desktop\AI4MATH\research\r2333\dc_probe.json', 'w') as f:
        json.dump({'cases': stat['cases'], 'edges_tested': tot_edges,
                   'neg1_count': len(stat['neg1']), 'neg1': stat['neg1'][:6],
                   'odd1': stat['odd1'], 'neg2_count': len(stat['neg2']),
                   'neg2': stat['neg2'][:6]}, f, indent=1)


if __name__ == '__main__':
    main()
