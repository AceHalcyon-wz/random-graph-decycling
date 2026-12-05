# -*- coding: utf-8 -*-
"""R1744-E (finite-n confirmation): where the deficit relaxation loses the content.

Among all A with |A| = k_max and e(G[A]) <= k_max (the R1744-A index set), split
by the cyclic-rank profile beta_i = e_i - v_i + 1 of the components of G[A].
A is a pseudoforest iff max_i beta_i <= 1; the relaxation only imposes
sum_i beta_i <= c(A) (equivalently e(A) <= |A|).

So the measurement below exhibits the mechanism: the relaxed set is dominated by
A whose cyclic rank is concentrated in a single (or few) components.
"""
from __future__ import annotations
import json, os, random, sys
from itertools import combinations
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1744b_deficit_finite import sample_er, bits

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def comp_profile(mask, adj, n):
    """component vertex sets of G[mask]; returns list of (v_count, e_count)."""
    seen = 0
    out = []
    m = mask
    while m:
        v = (m & -m).bit_length() - 1
        if (seen >> v) & 1:
            m &= m - 1
            continue
        # BFS
        stack = [v]
        seen |= 1 << v
        comp = 0
        while stack:
            x = stack.pop()
            comp |= 1 << x
            nb = adj[x] & mask & ~seen
            while nb:
                u = (nb & -nb).bit_length() - 1
                seen |= 1 << u
                stack.append(u)
                nb &= nb - 1
        vv = bits(comp)
        ee = 0
        cc = comp
        while cc:
            x = (cc & -cc).bit_length() - 1
            ee += bits(adj[x] & comp)
            cc &= cc - 1
        ee //= 2
        out.append((vv, ee))
        m &= m - 1
    return out


def main():
    rep = dict(runs=[])
    for n in (24, 28, 32):
        for seed in (1, 2):
            rng = random.Random(1000 * n + seed)
            es = sample_er(n, 3.0, rng)
            m = len(es)
            adj = [0] * n
            deg = [0] * n
            for (u, v) in es:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
                deg[u] += 1
                deg[v] += 1
            full = (1 << n) - 1
            # find k_max and the relaxed index set
            found = None
            for beta in range(0, n):
                k = n - beta
                cnt = 0
                prof = Counter()
                tot_rank = Counter()
                ncyc = Counter()
                nu = Counter()
                good = 0
                for B in (combinations(range(n), beta) if beta else [()]):
                    bm = 0
                    dB = 0
                    for x in B:
                        bm |= 1 << x
                        dB += deg[x]
                    eB = 0
                    for i in range(beta):
                        for j in range(i + 1, beta):
                            if (adj[B[i]] >> B[j]) & 1:
                                eB += 1
                    eA = m - dB + eB
                    if eA > k:
                        continue
                    cnt += 1
                    A = full & ~bm
                    cp = comp_profile(A, adj, n)
                    bs = [ee - vv + 1 for (vv, ee) in cp]
                    prof[max(bs) if bs else 0] += 1
                    tot_rank[sum(bs)] += 1
                    ncyc[sum(1 for x in bs if x >= 1)] += 1
                    nu[sum(max(0, x - 1) for x in bs)] += 1
                    if max(bs) <= 1:
                        good += 1
                if good > 0:
                    found = dict(n=n, seed=seed, m=m, k_max=k, R=cnt, N=good,
                                 max_beta_hist=dict(sorted(prof.items())),
                                 sum_beta_hist=dict(sorted(tot_rank.items())),
                                 n_cyc_hist=dict(sorted(ncyc.items())),
                                 nu_hist=dict(sorted(nu.items())))
                    break
            if found:
                rep['runs'].append(found)
                print('n=%-3d seed=%d k_max=%-3d R=%-6d N=%-4d  '
                      'max_beta hist=%s'
                      % (n, seed, found['k_max'], found['R'], found['N'],
                         found['max_beta_hist']), flush=True)
                print('        sum_beta hist=%s' % (found['sum_beta_hist'],), flush=True)
                print('        #cyclic-comp hist=%s  nu=sum(b-1)^+ hist=%s'
                      % (found['n_cyc_hist'], found['nu_hist']), flush=True)
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1744c_beta_profile.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
