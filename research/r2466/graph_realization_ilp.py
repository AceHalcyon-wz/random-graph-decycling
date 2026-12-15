#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Exact ILP realization of two disjoint d-vertex pseudoforest covers with beta<=nu_target."""
import itertools
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


def solve(d=4, c=0, beta=1, time_limit=120):
    n = 2 * d + c
    S = set(range(d))
    T = set(range(d, 2 * d))
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    eidx = {e: i for i, e in enumerate(pairs)}
    ne = len(pairs)
    masks = list(range(1, 1 << n))
    # only sets of size >=4 can be overfull in a simple graph
    masks = [m for m in masks if m.bit_count() >= 4]
    zidx = {m: ne + i for i, m in enumerate(masks)}
    nv = ne + len(masks)
    rows = []
    lbs = []
    ubs = []

    def edge_vec(W):
        row = {}
        r = W
        verts = []
        while r:
            b = r & -r
            verts.append(b.bit_length() - 1)
            r ^= b
        for a, b in itertools.combinations(verts, 2):
            row[eidx[(a, b)]] = 1
        return row

    # z_W = 1 iff e(W)>|W|, via two big-M inequalities
    for W in masks:
        k = W.bit_count()
        M = k * (k - 1) // 2
        row = edge_vec(W)
        row[zidx[W]] = -M
        rows.append(row); lbs.append(-np.inf); ubs.append(k)
        row = edge_vec(W)
        row[zidx[W]] = -M
        rows.append(row); lbs.append(k + 1 - M); ubs.append(np.inf)
    # S,T must be pseudoforests: no overfull subset inside either
    for W in masks:
        if (W & ~sum(1 << v for v in S)) == 0 or (W & ~sum(1 << v for v in T)) == 0:
            rows.append({zidx[W]: 1}); lbs.append(-np.inf); ubs.append(0)
    # every Z of size <d is not a cover: at least one overfull W disjoint from Z
    allmask = (1 << n) - 1
    for zr in range(d):
        for Z in itertools.combinations(range(n), zr):
            Zm = sum(1 << v for v in Z)
            avail = allmask ^ Zm
            row = {}
            for W in masks:
                if W & ~avail == 0:
                    row[zidx[W]] = 1
            if not row:
                print("no possible witness for Z", Z)
                return None
            rows.append(row); lbs.append(1); ubs.append(np.inf)
    # beta<=1: no two disjoint overfull sets. For beta=2, forbid triples (not implemented).
    if beta == 1:
        for i, W1 in enumerate(masks):
            for W2 in masks[i + 1:]:
                if W1 & W2 == 0:
                    rows.append({zidx[W1]: 1, zidx[W2]: 1})
                    lbs.append(-np.inf); ubs.append(1)
    else:
        raise NotImplementedError
    A = lil_matrix((len(rows), nv), dtype=float)
    for r, row in enumerate(rows):
        for j, x in row.items():
            A[r, j] = x
    cobj = np.zeros(nv)
    cobj[:ne] = 1
    print("d", d, "c", c, "n", n, "vars", nv, "rows", len(rows), flush=True)
    t0 = time.time()
    res = milp(cobj, integrality=np.ones(nv), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), np.array(lbs), np.array(ubs)),
               options={"time_limit": time_limit, "mip_rel_gap": 0})
    print("status", res.status, res.message, "elapsed", round(time.time() - t0, 1),
          "fun", res.fun, flush=True)
    if res.x is None:
        return None
    edges = [pairs[i] for i in range(ne) if res.x[i] > 0.5]
    zs = [W for W in masks if res.x[zidx[W]] > 0.5]
    print("edges", edges, flush=True)
    print("overfull sets", [[v for v in range(n) if W >> v & 1] for W in zs], flush=True)
    return edges


if __name__ == "__main__":
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    c = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    solve(d, c, 1)
