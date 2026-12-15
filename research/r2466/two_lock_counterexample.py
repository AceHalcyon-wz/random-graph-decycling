#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Adversarial two-lock constructions for d*s_min <= Cn and cycle-packing bounds."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets, smin  # noqa: E402


def k4_lock(d):
    assert d >= 3
    S = list(range(d))
    T = list(range(d, 2 * d))
    s0 = S[:3]
    t0 = T[:3]
    edges = []
    # triangles in each side
    for X in (s0, t0):
        for i in range(3):
            for j in range(i + 1, 3):
                edges.append((X[i], X[j]))
    # every s completes K4 with t0; every t completes K4 with s0
    for s in S:
        for t in t0:
            edges.append((s, t))
    for t in T:
        for s in s0:
            edges.append((s, t))
    return 2 * d, sorted(set(edges)), S, T


def theta_lock(d):
    """theta(2,2,2) role: branch points x=0,y=1 and internal points 2,3,4.
    Use T0 = W minus role vertex r=4; each s plays r with edges to 1 and 3
    (choose r internal on path 0-2-1? actual edges see below).
    Build W: paths 0-2-1, 0-3-1, 0-4-1. Remove 4 => edges 0-2,2-1,0-3,3-1.
    s connects 0,1. Then W_s is theta222.
    """
    assert d >= 4
    S = list(range(d))
    T = list(range(d, 2 * d))
    s0 = S[:4]  # vertices 0,1,2,3 roles
    t0 = T[:4]
    edges = []

    def core(x):
        a, b, c, e = x
        return [(a, c), (c, b), (a, e), (e, b)]

    edges += core(s0) + core(t0)
    # each s plays missing internal vertex 4: connects branch points 0,1
    for s in S:
        edges += [(s, t0[0]), (s, t0[1])]
    for t in T:
        edges += [(t, s0[0]), (t, s0[1])]
    return 2 * d, sorted(set(edges)), S, T


def audit(name, d, builder):
    n, edges, S, T = builder(d)
    K, sets = max_pf_sets(n, edges)
    A = set(T)
    Ap = set(S)
    print(name, "d", d, "n", n, "m", len(edges), "K", K, "nsets", len(sets),
          "S size", len(S), "T size", len(T),
          "T max?", sum(mask == sum(1 << v for v in T) for mask in sets),
          "S max?", sum(mask == sum(1 << v for v in S) for mask in sets))
    if len(sets) < 2:
        return
    dmax = max((a & ~b).bit_count() for a in sets for b in sets)
    sm = smin(n, edges)
    print("  dmax", dmax, "smin", sm, "ratio", dmax * sm / n,
          "2n/smin", 2 * n / sm, "E0", n - K)
    # list a few maximizers if not too many
    if len(sets) <= 20:
        for mask in sets:
            print("  set", [v for v in range(n) if mask >> v & 1])


def main():
    for d in (3, 4, 5, 6):
        audit("K4lock", d, k4_lock)
    for d in (4, 5, 6):
        audit("thetalock", d, theta_lock)


if __name__ == "__main__":
    main()
