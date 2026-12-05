# -*- coding: utf-8 -*-
"""R1735: exact chain factor in Z^pf (vertex version) -- the "chain product form".

G = K + a chain x - w_1 - ... - w_m - y  (m = L-1 internal vertices).
Claim:
   Z^pf_G(t) = sum_{A_K subset V(K), G_K[A_K] pseudoforest} t^{|A_K|} * F(A_K),
   F(A_K) = (1+t)^m                              if adding the whole chain is safe,
          = (1+t)^m - t^m                         if adding the whole chain would
                                                  create a SECOND cycle in a component.
"Safe" means: (x notin A or y notin A)  or  (x,y in A and rank(x-comp)+rank(y-comp) <= 1
and not (x~y and rank = 1)).
Corollary at the top layer: since [t^{m}]((1+t)^m - t^m) = 1 - 1 = 0, the critical A_K
contribute NOTHING to N_{k_max}; the safe ones contribute exactly 1.  Hence
   N_{k_max}(K+chain) = #{A_K : |A_K| = k_max(K), pseudoforest, chain-SAFE} <= N_{k_max}(K).
"""
from __future__ import annotations
import json, os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1733_chain_entropy import pseudoforest_profile

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def poly_from_profile(N):
    return list(N)


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def K_data(nK, edgesK):
    """for each vertex subset that is a pseudoforest, return
       (size, comp-label list, rank per comp) -- brute force."""
    adj = [[] for _ in range(nK)]
    for u, v in edgesK:
        adj[u].append(v)
        adj[v].append(u)
    out = []
    for mask in range(1 << nK):
        lab = [-1] * nK
        verts = []
        edges_cnt = []
        ok = True
        c = 0
        for s0 in range(nK):
            if (mask >> s0) & 1 and lab[s0] < 0:
                lab[s0] = c
                st = [s0]
                V = 0
                D = 0
                while st:
                    x = st.pop()
                    V += 1
                    for y in adj[x]:
                        if (mask >> y) & 1:
                            D += 1
                            if lab[y] < 0:
                                lab[y] = c
                                st.append(y)
                E = D // 2
                if E > V:
                    ok = False
                    break
                verts.append(V)
                edges_cnt.append(E)
                c += 1
        if not ok:
            continue
        rank = [edges_cnt[i] - verts[i] + 1 for i in range(c)]
        out.append((bin(mask).count('1'), tuple(lab), tuple(rank), mask))
    return out


def chain_factor_poly(nK, edgesK, x, y, m):
    """returns the claimed Z^pf polynomial of K + chain."""
    total = [0] * (nK + m + 1)
    safe_cnt = 0
    crit_cnt = 0
    for (sz, lab, rank, mask) in K_data(nK, edgesK):
        xin = (mask >> x) & 1
        yin = (mask >> y) & 1
        safe = True
        if xin and yin:
            if lab[x] == lab[y]:
                if rank[lab[x]] >= 1:
                    safe = False
            else:
                if rank[lab[x]] + rank[lab[y]] > 1:
                    safe = False
        # F = (1+t)^m   or   (1+t)^m - t^m
        from math import comb
        F = [comb(m, j) for j in range(m + 1)]   # (1+t)^m
        if not safe:
            F[m] -= 1                            # - t^m
        for j, c in enumerate(F):
            if c:
                total[sz + j] += c
        if safe:
            safe_cnt += 1
        else:
            crit_cnt += 1
    while len(total) > 1 and total[-1] == 0:
        total.pop()
    return total, safe_cnt, crit_cnt


def main():
    Ks = {
        'K4': (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        'K33': (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        'K5e': (5, [(i, j) for i in range(5) for j in range(i + 1, 5) if (i, j) != (0, 1)]),
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)]),
        'theta': (5, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 1)]),
    }
    rep = {}
    bad = tot = 0
    for name, (nK, eK) in Ks.items():
        for (x, y) in [(0, 1), (0, 2)]:
            for m in (1, 2, 3):
                if nK + m > 17:
                    continue
                # build
                edges = list(eK)
                n = nK
                prev = x
                for i in range(m):
                    edges.append((prev, n))
                    prev = n
                    n += 1
                edges.append((prev, y))
                N = pseudoforest_profile(n, edges)
                pred, sc, cc = chain_factor_poly(nK, eK, x, y, m)
                tot += 1
                ok = (N[:len(pred)] + [0] * (len(pred) - len(N))) == pred if len(N) <= len(pred) else False
                ok = (N == pred + [0] * (len(N) - len(pred))) if len(N) >= len(pred) else \
                     (pred == N + [0] * (len(pred) - len(N)))
                if not ok:
                    bad += 1
                    print('FACTOR FAIL %s x=%d y=%d m=%d\n  brute=%s\n  pred =%s'
                          % (name, x, y, m, N, pred), flush=True)
    print('chain factor: %d failures / %d' % (bad, tot))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(bad=bad, tot=tot), open(os.path.join(OUT, 'r1735_chain_factor.json'), 'w'))


if __name__ == '__main__':
    main()
