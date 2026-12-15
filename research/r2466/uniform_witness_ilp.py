#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""ILP for graphs with every 4-set pseudoforest and every 5-set non-pseudoforest."""
import itertools

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix


def solve(n=8, small=4, big=5, m=None):
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rows = []
    lb = []
    ub = []
    for k, limit, isbig in ((small, small, False), (big, big + 1, True)):
        for verts in itertools.combinations(range(n), k):
            vv = set(verts)
            row = np.zeros(len(pairs))
            for j, (a, b) in enumerate(pairs):
                if a in vv and b in vv:
                    row[j] = 1
            rows.append(row)
            if isbig:
                lb.append(limit)
                ub.append(np.inf)
            else:
                lb.append(-np.inf)
                ub.append(limit)
    if m is not None:
        row = np.ones(len(pairs))
        rows.append(row)
        lb.append(m)
        ub.append(m)
    A = csr_matrix(np.array(rows))
    res = milp(np.zeros(len(pairs)), integrality=np.ones(len(pairs)),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, np.array(lb), np.array(ub)),
               options={"time_limit": 60})
    print("status", res.status, res.message, "fun", res.fun)
    if res.x is None:
        return None
    edges = [pairs[i] for i, x in enumerate(res.x) if x > 0.5]
    print("n", n, "m", len(edges), "edges", edges)
    return edges


if __name__ == "__main__":
    for m in (16, 17, 18, 19):
        print("try m", m)
        E = solve(8, 4, 5, m)
        if E is not None:
            break
