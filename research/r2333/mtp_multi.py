# -*- coding: utf-8 -*-
"""R2333-A: edge-level multivariate positivity probe for T_c = Z_{u!~v}Z_{v!~w} - Z_1 Z.

Multigraph representation: H = list of (a,b) edges; edge i carries its own variable.
For every forest subset the class of the terminal partition is recorded.
T_c coefficients are indexed by the base-3 code of the multiset F + G.
"""
import sys, itertools, random, json
import numpy as np


def forest_data(edges, nv, u, v, w):
    """return codes (int64 array of base-3 masks) and class letters for forests."""
    m = len(edges)
    code = np.zeros(1 << m, dtype=np.int64)
    for i in range(m):
        code[1 << i] = 3 ** i
    # incremental codes
    codes = np.zeros(1 << m, dtype=np.int64)
    for mask in range(1, 1 << m):
        low = mask & (-mask)
        codes[mask] = codes[mask ^ low] + code[low]
    out_code, out_cl = [], []
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        ok = True
        mm, i = mask, 0
        while mm:
            if mm & 1:
                a, b = edges[i]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            mm >>= 1
            i += 1
        if not ok:
            continue
        ru, rv, rw = find(u), find(v), find(w)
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
        out_code.append(codes[mask])
        out_cl.append(cl)
    return np.array(out_code, dtype=np.int64), out_cl


def Tc_multi(edges, nv, u, v, w):
    """dict: base-3 code -> integer coefficient of T_c."""
    codes, cls = forest_data(edges, nv, u, v, w)
    m = len(edges)
    A = np.array([1 if c in 'nbc' else 0 for c in cls], dtype=np.int64)
    B = np.array([1 if c in 'nac' else 0 for c in cls], dtype=np.int64)
    N = np.array([1 if c == 'n' else 0 for c in cls], dtype=np.int64)
    keys = (codes[:, None] + codes[None, :]).ravel()
    W = (np.outer(A, B) - np.outer(N, np.ones_like(B))).ravel()
    tot = np.bincount(keys, weights=W, minlength=3 ** m).astype(np.int64)
    return {k: int(tot[k]) for k in range(len(tot)) if tot[k] != 0}, 3 ** m


def check(edges, nv, u, v, w, label=''):
    d, size = Tc_multi(edges, nv, u, v, w)
    neg = {k: c for k, c in d.items() if c < 0}
    return neg, len(d), size


def decode(code, m):
    out = []
    for i in range(m):
        out.append(code % 3)
        code //= 3
    return out


if __name__ == '__main__':
    # triangle sanity check: expect x_uw^2 + x_uw
    E = [(0, 1), (1, 2), (0, 2)]
    d, size = Tc_multi(E, 3, 0, 1, 2)
    print('triangle:', {tuple(decode(k, 3)): c for k, c in d.items()}, flush=True)
    # path u-x-v-w
    E = [(0, 1), (1, 2), (2, 3)]
    d, size = Tc_multi(E, 4, 0, 2, 3)
    print('path(u,x,v,w) terminals 0,2,3:', {tuple(decode(k, 3)): c for k, c in d.items()}, flush=True)
    # K4 on 0..3 plus pendant 3-4, terminals 0,1,2
    E = [(i, j) for i in range(4) for j in range(i + 1, 4)] + [(3, 4)]
    neg, nd, size = check(E, 5, 0, 1, 2)
    print('K4+pendant terminals(0,1,2): nonzero', nd, 'neg', neg, flush=True)
    d, _ = Tc_multi(E, 5, 0, 1, 2)
    print('   support:', sorted((tuple(decode(k, 7)), c) for k, c in d.items()), flush=True)
