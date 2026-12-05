# -*- coding: utf-8 -*-
"""R2334-A: scan the edge-level multivariate positivity of T_c on graphs with U-edges.

T_c(H) = Z_{u!~v} Z_{v!~w} - Z_{uvw} Z_H  in Z[x_e] (one variable per edge).
Conjecture MTP_multi: every coefficient is a nonnegative integer.

Strategy: enumerate graphs; per graph compute component-labelled forest list once.
"""
import sys, itertools, random, json, time
import numpy as np


def forest_comps(edges, nv):
    """list of (base3 code, comp tuple) over all forest subsets."""
    m = len(edges)
    pw = [3 ** i for i in range(m)]
    codes = np.zeros(1 << m, dtype=np.int64)
    for mask in range(1, 1 << m):
        low = mask & (-mask)
        codes[mask] = codes[mask ^ low] + pw[low.bit_length() - 1]
    out_c, out_comp = [], []
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        mm, i = mask, 0
        while mm:
            if mm & 1:
                a, b = edges[i]
                ra = a
                while par[ra] != ra:
                    par[ra] = par[par[ra]]
                    ra = par[ra]
                rb = b
                while par[rb] != rb:
                    par[rb] = par[par[rb]]
                    rb = par[rb]
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            mm >>= 1
            i += 1
        if not ok:
            continue
        root = []
        for x in range(nv):
            r = x
            while par[r] != r:
                r = par[r]
            root.append(r)
        out_c.append(codes[mask])
        out_comp.append(tuple(root))
    return np.array(out_c, dtype=np.int64), out_comp


def Tc_multi_from(comp_list, codes, u, v, w, m):
    A, B, N = [], [], []
    for comp in comp_list:
        ru, rv, rw = comp[u], comp[v], comp[w]
        if ru == rv == rw:
            cl = 'e'
        elif ru == rv:
            cl = 'a'
        elif rv == rw:
            cl = 'b'
        elif ru == rw:
            cl = 'c'
        else:
            cl = 'n'
        A.append(1 if cl in 'nbc' else 0)
        B.append(1 if cl in 'nac' else 0)
        N.append(1 if cl == 'n' else 0)
    A = np.array(A, dtype=np.int64)
    B = np.array(B, dtype=np.int64)
    N = np.array(N, dtype=np.int64)
    keys = (codes[:, None] + codes[None, :]).ravel()
    W = (np.outer(A, B) - np.outer(N, np.ones_like(B))).ravel()
    tot = np.bincount(keys, weights=W, minlength=3 ** m).astype(np.int64)
    return tot


def scan_graph(edges, nv, triples, m):
    codes, comps = forest_comps(edges, nv)
    bad = []
    for (u, v, w) in triples:
        tot = Tc_multi_from(comps, codes, u, v, w, m)
        if tot.min() < 0:
            bad.append(((u, v, w), int(tot.min()), int((tot < 0).sum())))
    return len(triples), bad


def main():
    t0 = time.time()
    report = {'cases': 0, 'bad': [], 'graphs': 0}
    # --- all graphs on n=4, all ordered triples with u<w
    nv = 4
    alle = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
    triples = [(u, v, w) for u in range(nv) for v in range(nv) for w in range(nv)
               if len({u, v, w}) == 3 and u < w]
    for mask in range(1 << len(alle)):
        edges = [alle[i] for i in range(len(alle)) if mask >> i & 1]
        if not edges:
            continue
        nc, bad = scan_graph(edges, nv, triples, len(edges))
        report['cases'] += nc
        report['graphs'] += 1
        if bad:
            report['bad'].append({'n': nv, 'edges': edges, 'bad': bad})
    print('n=4 done', report['cases'], 'bad', len(report['bad']), f'{time.time()-t0:.1f}s', flush=True)

    # --- n=5: all graphs with m<=7
    nv = 5
    alle = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
    triples = [(u, v, w) for u in range(nv) for v in range(nv) for w in range(nv)
               if len({u, v, w}) == 3 and u < w]
    cnt = 0
    for m in range(1, 8):
        for comb in itertools.combinations(alle, m):
            edges = list(comb)
            nc, bad = scan_graph(edges, nv, triples, m)
            report['cases'] += nc
            report['graphs'] += 1
            if bad:
                report['bad'].append({'n': nv, 'edges': edges, 'bad': bad})
            cnt += 1
    print('n=5 m<=7 done', report['cases'], 'bad', len(report['bad']), f'{time.time()-t0:.1f}s', flush=True)

    # --- random n=6,7,8 with U-edges
    rng = random.Random(20261106)
    for nv, mmin, mmax, trials in [(6, 6, 9, 120), (7, 7, 10, 120), (8, 8, 11, 80)]:
        alle = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
        triples = [(u, v, w) for u in range(nv) for v in range(nv) for w in range(nv)
                   if len({u, v, w}) == 3 and u < w]
        got = 0
        while got < trials:
            m = rng.randint(mmin, mmax)
            edges = rng.sample(alle, m)
            # keep only graphs with a U-edge under some triple
            ok = False
            for (u, v, w) in triples:
                term = {u, v, w}
                if any(a not in term and b not in term for a, b in edges):
                    ok = True
                    break
            if not ok:
                continue
            got += 1
            nc, bad = scan_graph(edges, nv, triples, m)
            report['cases'] += nc
            report['graphs'] += 1
            if bad:
                report['bad'].append({'n': nv, 'edges': edges, 'bad': bad})
        print(f'n={nv} random done', report['cases'], 'bad', len(report['bad']),
              f'{time.time()-t0:.1f}s', flush=True)

    print('TOTAL cases', report['cases'], 'graphs', report['graphs'], 'neg-bad', len(report['bad']))
    with open(r'D:\Users\15272\Desktop\AI4MATH\research\r2333\mtp_scan.json', 'w') as f:
        json.dump({'cases': report['cases'], 'graphs': report['graphs'],
                   'neg': report['bad'][:5], 'neg_count': len(report['bad'])}, f, indent=1)


if __name__ == '__main__':
    main()
