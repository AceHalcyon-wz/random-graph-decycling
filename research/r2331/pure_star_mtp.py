# -*- coding: utf-8 -*-
"""Decisive experiment: on PURE STAR graphs (F = empty public base family),
is T_c multivariate coefficientwise nonnegative when every non-terminal edge
carries its own variable x_i and every terminal edge carries t?

If yes, EVERY deletion-contraction crossing term Xi has A_Xi = Xi|_{F=empty}
>=_coeff 0, because A_Xi is a nonnegative integer linear combination of
x-coefficients of T_c.  Together with the eight-term lemma this closes K.
"""
import json
import os
import random
from collections import defaultdict

NEG = 'neg'


def mul(A, B):
    # x-exponent vector is encoded in BASE 3 (digit i = exponent of x_i,
    # values 0,1,2).  Exponents ADD, they must NOT be OR'ed: a forest pair
    # may contain the same non-terminal edge in BOTH forests (exponent 2).
    out = defaultdict(int)
    for ka, va in A.items():
        for kb, vb in B.items():
            out[(ka[0]+kb[0], ka[1]+kb[1])] += va*vb
    return dict(out)


def digits(xm, nvar):
    d = []
    for _ in range(nvar):
        d.append(xm % 3)
        xm //= 3
    return tuple(d)


def add(*Ds):
    out = defaultdict(int)
    for D in Ds:
        for k, v in D.items():
            out[k] += v
    return dict(out)


def sub(A, B):
    out = defaultdict(int)
    for k, v in A.items():
        out[k] += v
    for k, v in B.items():
        out[k] -= v
    return dict(out)


def build(pure, nt_edges, n_nt):
    """vertices 0,1,2 terminals; 3..2+n_nt non-terminal stars.
    pure[v] = (m0,m1,m2) multiplicities to terminals.
    nt_edges = list of (v,w) among non-terminal vertices (each its own x_i).
    Returns edge list: (u,v,is_nt,idx)."""
    edges = []
    for v in range(n_nt):
        pv = pure[v]
        for term, m in enumerate(pv):
            for _ in range(m):
                edges.append((3+v, term, 0, -1))
    for i, (x, y) in enumerate(nt_edges):
        edges.append((3+x, 3+y, 1, i))
    return edges


def classes(edges, nvar):
    m = len(edges)
    acc = [defaultdict(int) for _ in range(5)]
    for mask in range(1 << m):
        par = {}

        def find(x):
            while par.get(x, x) != x:
                par[x] = par.get(par[x], par[x])
                x = par[x]
            return x
        ok = True
        te = 0
        xm = 0
        for i in range(m):
            if not (mask >> i) & 1:
                continue
            u, v, isn, idx = edges[i]
            ru, rv = find(u), find(v)
            if ru == rv:
                ok = False
                break
            par[ru] = rv
            if isn:
                xm += 3 ** idx
            else:
                te += 1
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
        acc[cl][(te, xm)] += 1
    return [dict(d) for d in acc]


def main():
    rng = random.Random(20261115)
    rep = {'cases': 0, 'all_nonnegative': 0, 'negative': []}
    for case in range(300):
        n_nt = rng.randint(2, 4)
        pure = [tuple(rng.randint(0, 2) for _ in range(3))
                for _ in range(n_nt)]
        poss = [(i, j) for i in range(n_nt) for j in range(i+1, n_nt)]
        ne = rng.randint(1, min(4, len(poss)))
        nt_edges = rng.sample(poss, ne)
        edges = build(pure, nt_edges, n_nt)
        if len(edges) > 15:
            continue
        n, aa, bb, cc, ee = classes(edges, ne)
        Z = add(n, aa, bb, cc, ee)
        ZA = add(n, bb, cc)
        ZB = add(n, aa, cc)
        Tc = sub(mul(ZA, ZB), mul(n, Z))
        vals = [v for v in Tc.values() if v != 0]
        rep['cases'] += 1
        if any(v < 0 for v in vals):
            rep['negative'].append({'pure': pure, 'nt_edges': nt_edges,
                                    'min': min(vals),
                                    'n_neg': sum(1 for v in vals if v < 0)})
            if len(rep['negative']) >= 5:
                break
        else:
            rep['all_nonnegative'] += 1
        if case % 50 == 0:
            print('case', case, 'ok', rep['all_nonnegative'],
                  'neg', len(rep['negative']), flush=True)
    rep['summary'] = {'checked': rep['cases'],
                      'all_Tc_multivariate_nonnegative': rep['all_nonnegative'],
                      'negative_cases': len(rep['negative'])}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'pure_star_mtp.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)
    for x in rep['negative'][:3]:
        print('NEG', x, flush=True)


if __name__ == '__main__':
    main()
