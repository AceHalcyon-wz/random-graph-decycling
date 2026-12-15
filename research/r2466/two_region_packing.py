#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Analyze alternating-region witness packing and construct many-source shared-witness graphs."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets, pf_mask  # noqa: E402
from research.r2466.beta_packing import witness_masks, beta_packing  # noqa: E402


def alternating(n, edges, B, Bp):
    full = (1 << n) - 1
    C = full ^ (B | Bp)
    S = B & ~Bp
    T = Bp & ~B
    d = S.bit_count()
    ws = witness_masks(n, edges)
    cross = [w for w in ws if w & S and w & T and not (w & C) == 0 or
             (w & S and w & T)]
    # exact witnesses contained in C∪T∪{s} for each s
    per_s = {}
    remS = S
    while remS:
        b = remS & -remS
        s = b.bit_length() - 1
        allowed = C | T | b
        js = [w for w in ws if w & b and not (w & ~allowed)]
        per_s[s] = js
        remS ^= b
    return S, T, C, per_s, cross


def k4_shared(n_sources=6, n_T=3):
    """All sources s share the same three T vertices; s0 plus T forms K4."""
    S = list(range(n_sources))
    T = list(range(n_sources, n_sources + n_T))
    edges = []
    s0 = S[:3]
    for X in (s0, T):
        for i in range(3):
            for j in range(i + 1, 3):
                edges.append((X[i], X[j]))
    for s in S:
        for t in T:
            edges.append((s, t))
    # T-side blockers: each t with all s0 forms K4 already; no extra needed
    return len(S) + len(T), sorted(set(edges)), S, T


def audit_built(name, n, edges):
    K, sets = max_pf_sets(n, edges)
    print(name, "n", n, "m", len(edges), "K", K, "nsets", len(sets),
          "E0", n - K)
    if len(sets) > 1:
        dmax = max((a & ~b).bit_count() for a in sets for b in sets)
        print(" dmax", dmax)
    ws = witness_masks(n, edges)
    print(" witnesses", len(ws), "beta", beta_packing(n, edges, ws))
    return K, sets


def main():
    for d in (3, 4, 5, 6, 8):
        n, edges, S, T = k4_shared(d)
        K, sets = audit_built(f"sharedK4 d={d}", n, edges)
        B = sum(1 << v for v in S)
        Bp = sum(1 << v for v in T)
        print(" B/Bp min?", (full_check(B, K, n) if False else "see sets"),
              "Smax", B in sets, "Tmax", Bp in sets)


if __name__ == "__main__":
    main()
