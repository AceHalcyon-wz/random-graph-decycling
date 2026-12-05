# -*- coding: utf-8 -*-
"""R1746-A: component-size profile of MAXIMUM pseudoforests in G(n,c/n), n <= 34.

Why it matters for (L): N_{k_max} counts maximum pseudoforests.  If a maximum
pseudoforest decomposes into Theta(n) components of bounded size, the count is
generically e^{Theta(n)}; if it consists of O(1) components of size Theta(n),
the count is small for purely combinatorial reasons.  This script measures the
profile exactly (no sampling over A: full enumeration of the complement B).
"""
from __future__ import annotations
import json, os, random, sys
from itertools import combinations

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1744b_deficit_finite import sample_er, bits
from r1744c_beta_profile import comp_profile

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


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
        out = []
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
                sizes = sorted((vv for (vv, ee) in cp), reverse=True)
                out.append(dict(k=k, sizes=sizes, ncomp=len(sizes),
                                largest=sizes[0], tree=sum(1 for b in bs if b == 0)))
        if out:
            return dict(n=n, seed=seed, c=c, m=m, k_max=k, count=len(out),
                        profiles=[o['sizes'] for o in out][:6],
                        ncomp=[o['ncomp'] for o in out],
                        largest=[o['largest'] for o in out],
                        tree=[o['tree'] for o in out])
    return None


def main():
    rep = dict(runs=[])
    for n in (20, 24, 28, 32, 34):
        for seed in (1, 2):
            r = run(n, seed)
            if r is None:
                continue
            rep['runs'].append(r)
            print('n=%-3d s=%d k_max=%-3d N=%-4d ncomp=%s largest=%s tree=%s'
                  % (r['n'], r['seed'], r['k_max'], r['count'],
                     r['ncomp'][:6], r['largest'][:6], r['tree'][:6]), flush=True)
            print('        profiles=%s' % (r['profiles'][:3],), flush=True)
    print()
    print('largest component of a maximum pseudoforest:')
    for r in rep['runs']:
        print('   n=%-3d s=%d  largest/n = %s   ncomp/n = %s'
              % (r['n'], r['seed'],
                 ['%.3f' % (x / r['n']) for x in r['largest'][:6]],
                 ['%.3f' % (x / r['n']) for x in r['ncomp'][:6]]), flush=True)
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1746_component_profile.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
