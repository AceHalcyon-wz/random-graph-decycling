#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Exact ILP for two disjoint d-vertex minimum covers and prescribed matching number."""
import itertools
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix


def solve(d=4, c=0, nu=1, time_limit=120):
    S = list(range(d))
    T = list(range(d, 2 * d))
    C = list(range(2 * d, 2 * d + c))
    V = S + T + C
    types = []
    for am in range(1, 1 << d):
        A = {S[i] for i in range(d) if am >> i & 1}
        for bm in range(1, 1 << d):
            B = {T[i] for i in range(d) if bm >> i & 1}
            if c == 0:
                types.append(frozenset(A | B))
            else:
                # C-part restricted to empty or one vertex for tractability
                types.append(frozenset(A | B))
                for z in C:
                    types.append(frozenset(A | B | {z}))
    # deduplicate
    types = list(dict.fromkeys(types))
    index = {e: i for i, e in enumerate(types)}
    nvar = len(types)
    rows = []
    lb = []
    ub = []
    # matching number <= nu: for every nu+1 pairwise disjoint edge types, sum <= nu
    # for nu=1 this is pairwise incompatibility; general case use all (nu+1)-subsets is expensive.
    if nu == 1:
        for i, e in enumerate(types):
            for j in range(i + 1, nvar):
                f = types[j]
                if e.isdisjoint(f):
                    row = {i: 1, j: 1}
                    rows.append(row)
                    lb.append(-np.inf)
                    ub.append(1)
    else:
        raise NotImplementedError
    # every Z of size <d is not a cover: at least one selected edge disjoint from Z
    for zr in range(0, d):
        for Z in itertools.combinations(V, zr):
            Zs = set(Z)
            avoid = [i for i, e in enumerate(types) if e.isdisjoint(Zs)]
            if not avoid:
                # no edge can avoid Z, so Z is forced cover; infeasible model
                print("forced small Z", Z)
                return None
            rows.append({i: 1 for i in avoid})
            lb.append(1)
            ub.append(np.inf)
    A = lil_matrix((len(rows), nvar))
    for r, row in enumerate(rows):
        for j, val in row.items():
            A[r, j] = val
    print("d", d, "c", c, "vars", nvar, "constraints", len(rows), flush=True)
    t0 = time.time()
    res = milp(np.ones(nvar), integrality=np.ones(nvar), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A.tocsr(), np.array(lb), np.array(ub)),
               options={"time_limit": time_limit, "mip_rel_gap": 0})
    print("status", res.status, res.message, "elapsed", round(time.time() - t0, 1), flush=True)
    if res.x is None:
        return None
    chosen = [types[i] for i, x in enumerate(res.x) if x > 0.5]
    # independent exhaustive verification on the small vertex set
    n = 2 * d + c
    best = n + 1
    for mask in range(1 << n):
        if mask.bit_count() > best:
            continue
        if all(mask & sum(1 << v for v in e) for e in chosen):
            best = min(best, mask.bit_count())
    pair_disjoint = any(e.isdisjoint(f) for i, e in enumerate(chosen)
                        for f in chosen[i + 1:])
    Sm = sum(1 << v for v in S)
    Tm = sum(1 << v for v in T)
    assert best == d, best
    assert not pair_disjoint
    assert all(e & set(S) and e & set(T) for e in chosen)
    assert all(any(v in e for v in S) and any(v in e for v in T) for e in chosen)
    print("chosen", len(chosen), "edges", [sorted(e) for e in chosen], flush=True)
    print("independent exhaustive: tau", best, "nu=1, S/T covers",
          all(e & set(S) for e in chosen), all(e & set(T) for e in chosen), flush=True)
    return chosen


if __name__ == "__main__":
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    c = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    solve(d, c, 1)
