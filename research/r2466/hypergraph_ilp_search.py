#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""ILP search for hypergraphs with two disjoint minimum transversals and tau>3nu."""
import random
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix


def min_cover(n, edges, limit=None):
    A = np.zeros((len(edges), n))
    for i, e in enumerate(edges):
        A[i, list(e)] = 1
    res = milp(np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(csr_matrix(A), 1, np.inf),
               options={"time_limit": limit or 10})
    if res.x is None:
        return None, None
    return int(round(res.fun)), [i for i, x in enumerate(res.x) if x > 0.5]


def max_packing(n, edges, limit=None):
    # x_e binary; for each vertex sum incident x_e <=1
    A = np.zeros((n, len(edges)))
    for j, e in enumerate(edges):
        A[list(e), j] = 1
    res = milp(-np.ones(len(edges)), integrality=np.ones(len(edges)), bounds=Bounds(0, 1),
               constraints=LinearConstraint(csr_matrix(A), 0, 1),
               options={"time_limit": limit or 10})
    if res.x is None:
        return None
    return int(round(-res.fun))


def trial(rng, d, c, m, edge_size):
    n = 2 * d + c
    S = set(range(d))
    T = set(range(d, 2 * d))
    C = set(range(2 * d, n))
    edges = []
    # one private edge for each s with only that S vertex, plus one for each t with only that T
    for s in S:
        t = rng.choice(tuple(T))
        e = {s, t}
        if C and rng.random() < 0.7:
            e.add(rng.choice(tuple(C)))
        edges.append(frozenset(e))
    for t in T:
        s = rng.choice(tuple(S))
        e = {s, t}
        if C and rng.random() < 0.7:
            e.add(rng.choice(tuple(C)))
        edges.append(frozenset(e))
    while len(edges) < m:
        s = rng.choice(tuple(S))
        t = rng.choice(tuple(T))
        e = {s, t}
        pool = list(S - {s}) + list(T - {t}) + list(C)
        r = rng.randint(0, max(0, edge_size - 2))
        if pool and r:
            e.update(rng.sample(pool, min(r, len(pool))))
        edges.append(frozenset(e))
    edges = list(set(edges))
    tau, sol = min_cover(n, edges, 5)
    if tau != d:
        return None
    nu = max_packing(n, edges, 5)
    if nu is None:
        return None
    return tau, nu, n, edges, sol


def main():
    rng = random.Random(246611)
    t0 = time.time()
    tested = 0
    eligible = 0
    best = (0, None)
    for it in range(1200):
        d = rng.choice((3, 4, 5, 6, 8, 10))
        c = rng.choice((0, 0, 1, 2, 4, 8))
        m = rng.randint(2 * d, 10 * d + 20)
        es = rng.choice((2, 3, 4, 6))
        out = trial(rng, d, c, m, es)
        tested += 1
        if out is None:
            continue
        tau, nu, n, edges, sol = out
        eligible += 1
        ratio = tau / max(nu, 1)
        if ratio > best[0]:
            best = (ratio, out)
            print("best", best[0], "tau", tau, "nu", nu, "n", n, "m", len(edges),
                  "elapsed", round(time.time() - t0, 1), flush=True)
        if tau > 3 * nu:
            print("COUNTEREXAMPLE tau", tau, "nu", nu, "n", n,
                  "edges", [sorted(e) for e in edges], "sol", sol, flush=True)
            return
        if it % 50 == 0:
            print("it", it, "tested", tested, "eligible", eligible,
                  "best", best[0], flush=True)
    print("done eligible", eligible, "best", best[0])
    if best[1]:
        tau, nu, n, edges, sol = best[1]
        print("best instance tau", tau, "nu", nu, "edges", [sorted(e) for e in edges])


if __name__ == "__main__":
    main()
