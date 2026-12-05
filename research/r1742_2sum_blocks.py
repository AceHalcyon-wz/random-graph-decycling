# -*- coding: utf-8 -*-
"""R1742: is the 2-sum of 2-connected BLOCKS top-layer neutral (like chains)?

Test: glue r copies of K4 along edges (2-cuts) into a chain, so G_r has
n = 4 + 2(r-1), m = 6 + 5(r-1).  Compute N_{k_max} exactly and see whether the
growth is bounded / polynomial (bootstrap works, (L) reduces to a single block)
or exponential (it does not).
Same for K_{3,3} blocks and for theta/cycle blocks as controls.
"""
from __future__ import annotations
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1733_chain_entropy import pseudoforest_profile

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')

K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def glue_chain(r, block=K4, share=(0, 1)):
    """r copies of `block`, each glued to the next along the pair `share`."""
    n0 = max(max(u, v) for (u, v) in block) + 1
    edges = list(block)
    n = n0
    prev = share
    for _ in range(r - 1):
        s, t = prev
        remap = {s: s, t: t}
        for v in range(n0):
            if v not in remap:
                remap[v] = n
                n += 1
        for (u, v) in block:
            a, b = remap[u], remap[v]
            e = (min(a, b), max(a, b))
            if e not in edges and e not in ((min(s, t), max(s, t)),):
                pass
            edges.append(e)
        prev = (remap[share[0]], remap[share[1]])
    # dedupe exact duplicates (shared edge appears in both blocks)
    seen = []
    for e in edges:
        if e not in seen:
            seen.append(e)
    return n, seen


def main():
    print('r  n   m   k_max  N_kmax  sum_k N_k')
    rep = []
    for r in range(1, 6):
        n, e = glue_chain(r)
        if n > 18:
            break
        N = pseudoforest_profile(n, e)
        kmax = max(k for k in range(n + 1) if N[k] > 0)
        print('%d %2d %2d   %2d    %5d  %8d' % (r, n, len(e), kmax, N[kmax], sum(N)),
              flush=True)
        rep.append(dict(r=r, n=n, m=len(e), kmax=kmax, N=N[kmax], tot=sum(N)))
    print('--- control: r disjoint K4 (no gluing) ---')
    for r in range(1, 5):
        n = 4 * r
        if n > 18:
            break
        e = []
        for i in range(r):
            e += [(i * 4 + u, i * 4 + v) for (u, v) in K4]
        N = pseudoforest_profile(n, e)
        kmax = max(k for k in range(n + 1) if N[k] > 0)
        print('%d %2d %2d   %2d    %5d' % (r, n, len(e), kmax, N[kmax]), flush=True)
    os.makedirs(OUT, exist_ok=True)
    json.dump(rep, open(os.path.join(OUT, 'r1742_2sum_blocks.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
