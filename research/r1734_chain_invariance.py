# -*- coding: utf-8 -*-
"""R1734: "chain invariance" test at the TOP layer.

Claim (to test): if G is obtained from a graph K by attaching chains of length
L_i >= 2 between pairs of vertices of K (paths whose internal vertices are new,
degree 2), then
    (i)  k_max(G) = k_max(K) + sum_i (L_i - 1)          [#chain internal vertices]
    (ii) N_{k_max}(G) = N_{k_max}(K)                    [no new maximum solutions]
If (ii) holds, the chain part of the ER 2-core contributes NOTHING to N_{k_max},
and (L) reduces to the 2-connected kernel blocks.
"""
from __future__ import annotations
import json, os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1733_chain_entropy import pseudoforest_profile

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')

KERNELS = {
    'K4': (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
    'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
    'K5e': (5, [(i, j) for i in range(5) for j in range(i + 1, 5) if (i, j) != (0, 1)]),
    'diamond': (4, [(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)]),
    'theta222': (5, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 1)]),
    'K23': (5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)]),
    'C5sq': (5, [(i, (i + 1) % 5) for i in range(5)] + [(i, (i + 2) % 5) for i in range(5)]),
}


def attach_chains(n0, base, chains):
    """chains = list of (x, y, L); returns (n, edges, n_internal)"""
    edges = list(base)
    n = n0
    internal = 0
    for (x, y, L) in chains:
        prev = x
        for i in range(L - 1):
            edges.append((prev, n))
            prev = n
            n += 1
            internal += 1
        edges.append((prev, y))
    return n, edges, internal


def top(n, edges):
    N = pseudoforest_profile(n, edges)
    kmax = max(k for k in range(n + 1) if N[k] > 0)
    return kmax, N[kmax]


def main():
    rep = {}
    bad_i = bad_ii = cnt = 0
    for name, (n0, base) in KERNELS.items():
        k0, m0 = top(n0, base)
        rep[name] = dict(n=n0, kmax=k0, Nkmax=m0)
        print('%-9s n=%d m=%d  k_max=%d  N=%d' % (name, n0, len(base), k0, m0), flush=True)
        pairs = list(itertools.combinations(range(n0), 2))
        cases = []
        for (x, y) in pairs[:8]:
            for L in (2, 3):
                cases.append([(x, y, L)])
        for (x, y) in pairs[:4]:
            cases.append([(x, y, 2), (y, (y + 1) % n0 if (y + 1) % n0 != y else (y + 2) % n0, 2)])
        for ch in cases:
            n, e, internal = attach_chains(n0, base, ch)
            if n > 15:
                continue
            k, m = top(n, e)
            cnt += 1
            ok1 = (k == k0 + internal)
            ok2 = (m == m0)
            if not ok1:
                bad_i += 1
            if not ok2:
                bad_ii += 1
            if not (ok1 and ok2):
                print('   FAIL %s chains=%s : k=%d (want %d) N=%d (want %d)'
                      % (name, ch, k, k0 + internal, m, m0), flush=True)
    print('chain invariance: (i) k_max failures %d / %d ; (ii) N_kmax failures %d / %d'
          % (bad_i, cnt, bad_ii, cnt))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(bad_i=bad_i, bad_ii=bad_ii, cnt=cnt, kernels=rep),
              open(os.path.join(OUT, 'r1734_chain_inv.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
