# -*- coding: utf-8 -*-
"""R1733: does the CHAIN part of the ER 2-core carry entropy at the TOP layer?

Setting.  A "kernel" K (small 2-connected graph) plus one chain of length L between
two kernel vertices x,y (a path x-w_1-...-w_{L-1}-y).  We count, exactly,
    N_k = #{A subset V : G[A] is a pseudoforest, |A| = k},
and study how N_{k_max} depends on L.

Outcome decides the user's proposed reduction:
  if N_{k_max} = poly(L) (or O(1))  -> chains are entropy-free at the top layer and
     (L) reduces to "single 2-connected kernel block";
  if N_{k_max} = exp(Theta(L))      -> chains DO carry entropy and the reduction
     fails (the chain factor itself must be shown to vanish).
"""
from __future__ import annotations
import json, os, sys
from itertools import combinations

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def pseudoforest_profile(n, edges):
    """N[k] = # of A subset V with |A| = k and G[A] a pseudoforest."""
    N = [0] * (n + 1)
    adj = [[] for _ in range(n)]
    for (u, v) in edges:
        adj[u].append(v)
        adj[v].append(u)
    for mask in range(1 << n):
        k = bin(mask).count('1')
        # components of G[mask]
        seen = 0
        ok = True
        seenmask = 0
        for s0 in range(n):
            if (mask >> s0) & 1 and not ((seenmask >> s0) & 1):
                stack = [s0]
                seenmask |= 1 << s0
                verts = 0
                degsum = 0
                while stack:
                    x = stack.pop()
                    verts += 1
                    for y in adj[x]:
                        if (mask >> y) & 1:
                            degsum += 1
                            if not ((seenmask >> y) & 1):
                                seenmask |= 1 << y
                                stack.append(y)
                if degsum // 2 > verts:
                    ok = False
                    break
        if ok:
            N[k] += 1
    return N


def kernel_plus_chain(L, kernel='K4'):
    if kernel == 'K4':
        base = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
        n = 4
    elif kernel == 'K33':
        base = [(i, 3 + j) for i in range(3) for j in range(3)]
        n = 6
    else:
        raise ValueError
    # chain from 0 to 1 of length L  (L >= 2; L=1 would duplicate edge (0,1))
    edges = list(base)
    prev = 0
    for i in range(L - 1):
        nxt = n + i
        edges.append((prev, nxt))
        prev = nxt
    edges.append((prev, 1))
    nn = n + L - 1
    return nn, edges


def main():
    rep = {}
    print('K4 + one chain of length L between two kernel vertices')
    print('  L   n   m   k_max   N_kmax   sum_k N_k')
    for L in range(2, 13):
        n, e = kernel_plus_chain(L, 'K4')
        if n > 17:
            break
        N = pseudoforest_profile(n, e)
        kmax = max(k for k in range(n + 1) if N[k] > 0)
        print('  %2d %2d %2d   %2d      %5d   %8d' % (L, n, len(e), kmax, N[kmax], sum(N)))
        rep['K4_L%d' % L] = dict(n=n, m=len(e), kmax=kmax, Nkmax=N[kmax], tot=sum(N))
    print('K33 + one chain')
    print('  L   n   m   k_max   N_kmax')
    for L in range(2, 10):
        n, e = kernel_plus_chain(L, 'K33')
        if n > 17:
            break
        N = pseudoforest_profile(n, e)
        kmax = max(k for k in range(n + 1) if N[k] > 0)
        print('  %2d %2d %2d   %2d      %5d' % (L, n, len(e), kmax, N[kmax]))
        rep['K33_L%d' % L] = dict(n=n, m=len(e), kmax=kmax, Nkmax=N[kmax])
    os.makedirs(OUT, exist_ok=True)
    json.dump(rep, open(os.path.join(OUT, 'r1733_chain.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
