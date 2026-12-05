# -*- coding: utf-8 -*-
"""R2344: bipartition monotonicity test C(S+e)-C(S) >= 0 for forests S.
Saves the exact counterexample data to mono_test.json."""
import json
import os
import random
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
from base_edge_verify import t as tv                      # noqa: E402
from A_sum_general import fam_data                        # noqa: E402


def Qv(d):
    g, al, be, ga, ep, D = d
    return sp.expand((al+ga)*(be+ga)-g*(ep+D-ga))


def Bv(x, y):
    return sp.expand((Qv(tuple(sp.expand(p+q) for p, q in zip(x, y)))
                      - Qv(x)-Qv(y))/2)


def contracted_forest_agg(E, n, M, F, u, v):
    new, nxt = {}, 0
    for x in range(n):
        if x == v:
            continue
        new[x] = nxt
        nxt += 1
    new[v] = new[u]
    Ec = [(new[a], new[b]) for i, (a, b) in enumerate(E) if i in F]
    newM = []
    for x in range(n):
        if x == v:
            continue
        newM.append(tuple(M[u][i]+M[v][i] for i in range(3))
                    if x == u else M[x])
    return fam_data(frozenset(range(len(Ec))), Ec, nxt, newM)


def roots(n, S):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for a, b in S:
        par[f(a)] = f(b)
    return f


def main():
    rng = random.Random(20261202)
    tot = bad = 0
    worst = None
    examples = []
    for trial in range(120):
        n = rng.randint(3, 5)
        poss = [(i, j) for i in range(n) for j in range(i+1, n)]
        rng.shuffle(poss)
        par = list(range(n))

        def f(x, par=par):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        S = []
        for a, b in poss:
            if rng.random() < 0.6 and f(a) != f(b):
                par[f(a)] = f(b)
                S.append((a, b))
        if not S:
            continue
        cand = [(a, b) for (a, b) in poss
                if (a, b) not in S and (b, a) not in S]
        rng.shuffle(cand)
        e = None
        for a, b in cand:
            if roots(n, S)(a) != roots(n, S)(b):
                e = (a, b)
                break
        if e is None:
            continue
        M = [tuple(rng.randint(0, 2) for _ in range(3)) for _ in range(n)]
        u, v = e
        k = len(S)
        C0 = sp.Integer(0)
        C1 = sp.Integer(0)
        for mask in range(1 << k):
            F = frozenset(i for i in range(k) if (mask >> i) & 1)
            H = frozenset(i for i in range(k) if not ((mask >> i) & 1))
            dF = fam_data(F, S, n, M)
            dH = fam_data(H, S, n, M)
            C0 += Bv(dF, dH)
            dFm = contracted_forest_agg(S, n, M, F, u, v) if F else \
                fam_data(frozenset(), [], n, M)
            dHm = contracted_forest_agg(S, n, M, H, u, v) if H else \
                fam_data(frozenset(), [], n, M)
            C1 += Bv(dFm, dH)+Bv(dF, dHm)
        vals = [int(x) for x in sp.Poly(sp.expand(C1-C0), tv).coeffs()]
        tot += 1
        if min(vals) < 0:
            bad += 1
            if worst is None or min(vals) < worst[0]:
                worst = (min(vals), n, S, list(e), M)
            examples.append({'min': min(vals), 'n': n,
                             'S': S, 'e': list(e), 'M': M})
    rep = {'forest_pairs': tot, 'negative': bad,
           'worst': None if worst is None else {
               'min': worst[0], 'n': worst[1], 'S': worst[2],
               'e': worst[3], 'M': worst[4]},
           'examples': examples[:5]}
    print(json.dumps(rep, ensure_ascii=False), flush=True)
    with open(os.path.join(HERE, 'mono_test.json'), 'w',
              encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
