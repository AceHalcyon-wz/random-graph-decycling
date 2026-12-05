# -*- coding: utf-8 -*-
"""R1745-A: exact deficit identity for maximal pseudoforests + finite-n check.

For A a pseudoforest with B = V \\ A, k = |A|, r = e(G)-n:
    e(G[A]) = e(G) - sum_B deg + e(G[B]),
    e(G[A]) = k - c(A) + beta(A),      beta(A) = sum_i beta_i,
so   e(G[B]) = sum_{b in B}(deg(b)-1) - r - (c(A) - beta(A)),
and c(A) - beta(A) = #{tree components of G[A]}.  Hence the exact identity
    e(G[B]) = sum_B (deg-1) - r - #{tree components}.              (ID)
Corollary (e(G[B]) >= 0):
    sum_B (deg-1) >= r + #{tree components} >= r.
This script (i) gates (ID) on random forests/pseudoforests, and (ii) reports
e(G[B]), #{tree comps} and (ID)'s two sides for *maximum* pseudoforests of
G(n,c/n) at n <= 34 (data reused from the R1744c enumerator).
"""
from __future__ import annotations
import io, json, os, random, sys
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1744b_deficit_finite import sample_er, bits
from r1744c_beta_profile import comp_profile

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def gate_identity(nmax=9, trials=120, seed=7):
    """random graphs; every pseudoforest A (all sizes) must satisfy (ID)."""
    rng = random.Random(seed)
    bad = tot = 0
    for n in range(3, nmax + 1):
        allpairs = [(u, v) for u in range(n) for v in range(u + 1, n)]
        for _ in range(trials // (nmax - 2)):
            m = rng.randrange(n - 1, min(len(allpairs), 2 * n) + 1)
            es = rng.sample(allpairs, m)
            adj = [0] * n
            deg = [0] * n
            for (u, v) in es:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
                deg[u] += 1
                deg[v] += 1
            r = m - n
            A = (1 << n) - 1
            for mask in range(1, 1 << n):
                cp = comp_profile(mask, adj, n)
                bs = [ee - vv + 1 for (vv, ee) in cp]
                if max(bs) > 1:
                    continue                      # not a pseudoforest
                eA = sum(ee for (vv, ee) in cp)
                eB = m - sum(deg[x] for x in range(n) if (mask >> x) & 1) + eA
                tree = sum(1 for b in bs if b == 0)
                sumA = sum(deg[x] for x in range(n) if (mask >> x) & 1)
                lhs = eB
                rhs = (2 * m - sumA) - (n - bits(mask)) - r - tree
                tot += 1
                bad += (lhs != rhs)
    return dict(cases=tot, mismatches=bad)


def maxpf_census(n, seed):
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
    for beta in range(0, n):
        k = n - beta
        found = []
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
            A = full & ~bm
            cp = comp_profile(A, adj, n)
            bs = [ee - vv + 1 for (vv, ee) in cp]
            if max(bs) <= 1:
                found.append((eB, sum(1 for b in bs if b == 0), dB, k, m - n))
        if found:
            return dict(n=n, seed=seed, m=m, k_max=k, count=len(found),
                        eB=[f[0] for f in found][:12],
                        tree=[f[1] for f in found][:12],
                        dB=[f[2] for f in found][:12],
                        r=m - n)
    return None


def main():
    rep = {}
    rep['gate_identity'] = gate_identity()
    print('gate (ID) on random pseudoforests:', rep['gate_identity'], flush=True)
    rows = []
    for n in (20, 24, 28, 32, 34):
        for seed in (1, 2):
            r = maxpf_census(n, seed)
            if r is None:
                continue
            rows.append(r)
            print('n=%-3d s=%d k_max=%-3d N=%-4d r=%-3d  e(B) values=%s  #tree=%s'
                  % (r['n'], r['seed'], r['k_max'], r['count'], r['r'],
                     r['eB'], r['tree']), flush=True)
    rep['maxpf'] = rows
    print()
    print('summary: e(G[B]) for maximum pseudoforests  (0 => B independent)')
    allv = [v for r in rows for v in r['eB']]
    print('   values:', allv)
    print('   max =', max(allv) if allv else None,
          ' fraction zero = %.2f' % (sum(1 for v in allv if v == 0) / max(len(allv), 1)))
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1745_deficit_identity.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
