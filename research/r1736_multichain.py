# -*- coding: utf-8 -*-
"""R1736: top-layer multi-chain reduction.

Conjecture: for G = K + chains C_1..C_r (chain i of length L_i, m_i = L_i-1 internal
vertices between x_i,y_i in V(K)),
   (i)  k_max(G) = k_max(K) + sum_i m_i ,
   (ii) N_{k_max}(G) = #{ A_K subset V(K) : G_K[A_K] pseudoforest, |A_K| = k_max(K),
                        and G[A_K u all chain-internal vertices] pseudoforest } .
(ii) says: the chains add NO entropy at the top layer, they only FILTER the maxima
of K.  Hence N_{k_max}(G) <= N_{k_max}(K) and  (L)(G) <= (L)(K).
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
    'theta': (5, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 1)]),
    'C5sq': (5, [(i, (i + 1) % 5) for i in range(5)] + [(i, (i + 2) % 5) for i in range(5)]),
}


def attach(n0, base, chains):
    edges = list(base)
    n = n0
    internals = []
    for (x, y, m) in chains:
        prev = x
        for i in range(m):
            edges.append((prev, n))
            internals.append(n)
            prev = n
            n += 1
        edges.append((prev, y))
    return n, edges, internals


def pf(n, edges, mask):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    lab = [-1] * n
    for s0 in range(n):
        if (mask >> s0) & 1 and lab[s0] < 0:
            c = s0
            lab[s0] = s0
            st = [s0]
            V = D = 0
            while st:
                x = st.pop()
                V += 1
                for y in adj[x]:
                    if (mask >> y) & 1:
                        D += 1
                        if lab[y] < 0:
                            lab[y] = s0
                            st.append(y)
            if D // 2 > V:
                return False
    return True


def count_filtered(nK, eK, chains, ktar, internals):
    cnt = 0
    for mask in range(1 << nK):
        if bin(mask).count('1') != ktar:
            continue
        if not pf(nK, eK, mask):
            continue
        full = mask
        for w in internals:
            full |= 1 << w
        nn = max(nK, max(internals) + 1) if internals else nK
        # need the full edge list of G to test
        cnt += 1
    return cnt


def main():
    rep = {}
    bad_i = bad_ii = cnt = 0
    for name, (n0, base) in KERNELS.items():
        N0 = pseudoforest_profile(n0, base)
        k0 = max(k for k in range(n0 + 1) if N0[k] > 0)
        pairs = list(itertools.combinations(range(n0), 2))
        configs = []
        for (x, y) in pairs[:5]:
            configs.append([(x, y, 1)])
            configs.append([(x, y, 2)])
        for (x, y) in pairs[:3]:
            for (u, v) in pairs[1:4]:
                configs.append([(x, y, 1), (u, v, 2)])
        configs.append([(pairs[0][0], pairs[0][1], 1), (pairs[1][0], pairs[1][1], 1),
                        (pairs[2][0], pairs[2][1], 1)])
        for ch in configs:
            n, e, internal = attach(n0, base, ch)
            if n > 16:
                continue
            NG = pseudoforest_profile(n, e)
            kG = max(k for k in range(n + 1) if NG[k] > 0)
            cnt += 1
            tot_m = sum(c[2] for c in ch)
            if kG != k0 + tot_m:
                bad_i += 1
                print('  (i) FAIL %s %s : k=%d want %d' % (name, ch, kG, k0 + tot_m), flush=True)
                continue
            # filtered count
            predict = 0
            for mask in range(1 << n0):
                if bin(mask).count('1') != k0:
                    continue
                if not pf(n0, base, mask):
                    continue
                full = mask
                for w in internal:
                    full |= 1 << w
                if pf(n, e, full):
                    predict += 1
            if predict != NG[kG]:
                bad_ii += 1
                print('  (ii) FAIL %s %s : N=%d want %d' % (name, ch, NG[kG], predict), flush=True)
    print('multi-chain: (i) %d failures / %d ; (ii) %d failures / %d'
          % (bad_i, cnt, bad_ii, cnt))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(bad_i=bad_i, bad_ii=bad_ii, cnt=cnt),
              open(os.path.join(OUT, 'r1736_multichain.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
