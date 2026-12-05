# -*- coding: utf-8 -*-
"""R1746-C: is N_{k_max} carried by the giant unicyclic blob alone?

For each maximum pseudoforest A of G(n,c/n), n <= 34, record the vertex set of
its largest component (the "blob").  Measure
   N   = #maximum pseudoforests,
   #blob = #distinct blob vertex sets,
   inj  = whether  blob |-> A  is injective (i.e. #blob == N).
If injective, N_{k_max} is exactly the number of giant unicyclic induced
subgraphs of the right size, which is the counting object identified by R1746-B.
"""
from __future__ import annotations
import json, os, random, sys
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1744b_deficit_finite import sample_er, bits
from r1744c_beta_profile import comp_profile

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def comps(mask, adj):
    """list of component bitmasks."""
    seen = 0
    out = []
    m = mask
    while m:
        v = (m & -m).bit_length() - 1
        if (seen >> v) & 1:
            m &= m - 1
            continue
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
        out.append(comp)
        m &= m - 1
    return out


def run(n, seed, c=3.0):
    rng = random.Random(1000 * n + seed)
    es = sample_er(n, c, rng)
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
        blobs = []
        nA = 0
        for B in (combinations(range(n), beta) if beta else [()]):
            bm = 0
            for x in B:
                bm |= 1 << x
            A = full & ~bm
            eA = 0
            aa = A
            while aa:
                x = (aa & -aa).bit_length() - 1
                eA += bits(adj[x] & A)
                aa &= aa - 1
            eA //= 2
            if eA > k:
                continue
            cp = comp_profile(A, adj, n)
            bs = [ee - vv + 1 for (vv, ee) in cp]
            if max(bs) <= 1:
                nA += 1
                cs = comps(A, adj)
                big = max(cs, key=lambda z: bits(z))
                blobs.append(big)
        if nA:
            return dict(n=n, seed=seed, c=c, m=m, k_max=k, N=nA,
                        n_distinct_blob=len(set(blobs)),
                        blob_sizes=sorted({bits(b) for b in blobs}),
                        injective=(len(set(blobs)) == nA))
    return None


def main():
    rep = dict(runs=[])
    for n in (20, 24, 28, 32, 34):
        for seed in (1, 2):
            r = run(n, seed)
            if r is None:
                continue
            rep['runs'].append(r)
            print('n=%-3d s=%d k_max=%-3d  N=%-4d  #distinct-blob=%-4d  injective=%s  blob sizes=%s'
                  % (r['n'], r['seed'], r['k_max'], r['N'], r['n_distinct_blob'],
                     r['injective'], r['blob_sizes']), flush=True)
    tot = sum(1 for r in rep['runs'] if r['injective'])
    print('\ninjective (blob -> A) : %d / %d runs' % (tot, len(rep['runs'])))
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1746c_blob_injective.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
