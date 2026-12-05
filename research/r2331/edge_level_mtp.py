# -*- coding: utf-8 -*-
"""THE UNIFIED OBSTACLE: all residual negatives come from epsilon (the
all-connected class e) losing its edge-level support when forests are
compressed to five class counts with a single weight t.

DECISIVE TEST: give EVERY edge (terminal edges AND non-terminal U edges) its
own variable.  Then W_f = eps_f (g_f - 1) and g_f gamma_f - eps_f >= 0 are
MONOMIAL-TO-MONOMIAL cancellations with no degree collapse, so the cross
factor eps_1 g_2 vs g_1 gamma_2 mismatch disappears.

If T_c = (n+b+c)(n+a+c) - n Z has nonnegative coefficient for EVERY monomial
in the per-edge variables (exponents 0,1,2), then specialising w_e = t gives
T_c >=_coeff 0 on pure star graphs, hence A_Xi >= 0, hence K, hence (L).

Encoding: exponent vector alpha in {0,1,2}^m is stored in base 3,
code = sum alpha_i * 3^i.  Convolution adds codes digitwise (no carry since
each exponent <= 2).
"""
import json
import os
import random
from collections import defaultdict


def forest_classes(edges, terminals=(0, 1, 2)):
    """five class polynomials as {code: coefficient}, code = base-3 exponent
    vector of the selected edge set (exponent 1 for each chosen edge)."""
    m = len(edges)
    pw = [3**i for i in range(m)]
    acc = [defaultdict(int) for _ in range(5)]
    for mask in range(1 << m):
        par = {}

        def find(x):
            while par.get(x, x) != x:
                par[x] = par.get(par[x], par[x])
                x = par[x]
            return x
        ok = True
        code = 0
        for i in range(m):
            if not (mask >> i) & 1:
                continue
            u, v = edges[i]
            ru, rv = find(u), find(v)
            if ru == rv:
                ok = False
                break
            par[ru] = rv
            code += pw[i]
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
        acc[cl][code] += 1
    return [dict(d) for d in acc]


def conv(A, B):
    out = defaultdict(int)
    for ka, va in A.items():
        for kb, vb in B.items():
            out[ka+kb] += va*vb
    return dict(out)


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


def make_edges(pure, U, n):
    edges = []
    for v in range(n):
        for term, k in enumerate(pure[v]):
            for _ in range(k):
                edges.append((3+v, term))
    for x, y in U:
        edges.append((3+x, 3+y))
    return edges


def main():
    rng = random.Random(20261203)
    rep = {'checked': 0, 'all_nonnegative': 0, 'negative': []}
    for case in range(400):
        n = rng.randint(2, 5)
        pure = [tuple(rng.randint(0, 2) for _ in range(3))
                for _ in range(n)]
        poss = [(i, j) for i in range(n) for j in range(i+1, n)]
        ne = rng.randint(0, min(5, len(poss)))
        U = rng.sample(poss, ne)
        edges = make_edges(pure, U, n)
        if len(edges) > 14:
            continue
        n_cl, a_cl, b_cl, c_cl, e_cl = forest_classes(edges)
        Z = add(n_cl, a_cl, b_cl, c_cl, e_cl)
        Tc = sub(conv(add(n_cl, b_cl, c_cl), add(n_cl, a_cl, c_cl)),
                 conv(n_cl, Z))
        vals = [v for v in Tc.values() if v != 0]
        rep['checked'] += 1
        if any(v < 0 for v in vals):
            rep['negative'].append({'case': case, 'pure': pure, 'U': U,
                                    'm': len(edges), 'min': min(vals),
                                    'n_neg': sum(1 for v in vals if v < 0)})
            if len(rep['negative']) >= 5:
                break
        else:
            rep['all_nonnegative'] += 1
        if case % 100 == 0:
            print('case', case, 'ok', rep['all_nonnegative'], flush=True)
    rep['summary'] = {'checked': rep['checked'],
                      'all_monomials_nonnegative': rep['all_nonnegative'],
                      'negative_cases': len(rep['negative'])}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'edge_level_mtp.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)
    for x in rep['negative'][:3]:
        print('NEG', x, flush=True)


if __name__ == '__main__':
    main()
