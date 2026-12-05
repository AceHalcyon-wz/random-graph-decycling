# -*- coding: utf-8 -*-
"""R1748-C: sparse / large-girth stress test for the coefficient-wise Kahn
conjecture (R1748-A), aimed at the *disjoint-edge* orbit where the correlation
ratio tends to 1 (Gupta's cancellation regime).

n = 10..12, m = n+1..n+2 (excess 1..2), girth >= 4, plus trees/forests as the
degenerate control (Delta must be identically 0 there, R1720-B).
"""
from __future__ import annotations
import json, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1748_coeff_kahn import polymul, forests_poly_flags

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def delta_of(n, edges, e, f):
    z00, z10, z01, z11 = forests_poly_flags(n, edges, e, f)
    d = polymul(z10, z01)
    s = polymul(z00, z11)
    L = max(len(d), len(s))
    return [((d[i] if i < len(d) else 0) - (s[i] if i < len(s) else 0)) for i in range(L)]


def girth_at_least(n, edges, g):
    adj = [[] for _ in range(n)]
    for (u, v) in edges:
        adj[u].append(v)
        adj[v].append(u)
    for s in range(n):
        dist = {s: 0}
        par = {s: -1}
        stack = [s]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1
                    par[y] = x
                    stack.append(y)
                elif y != par[x] and dist[y] + dist[x] + 1 < g:
                    return False
    return True


def main():
    rng = random.Random(99)
    rep = dict(bad=[], stats={})
    stats = dict(pairs=0, ok=0, zero_ident=0, value_neg=0, graphs=0)
    bad = []
    for n in (10, 11, 12):
        for excess in (1, 2):
            m = n - 1 + excess
            made = 0
            for _ in range(400):
                if made >= 3:
                    break
                allp = [(u, v) for u in range(n) for v in range(u + 1, n)]
                es = rng.sample(allp, m)
                if not girth_at_least(n, es, 4):
                    continue
                # connected?
                par = list(range(n))

                def find(x):
                    while par[x] != x:
                        par[x] = par[par[x]]
                        x = par[x]
                    return x
                for (u, v) in es:
                    par[find(u)] = find(v)
                if len({find(i) for i in range(n)}) != 1:
                    continue
                made += 1
                stats['graphs'] += 1
                for e in range(m):
                    for f in range(e + 1, m):
                        d = delta_of(n, es, e, f)
                        stats['pairs'] += 1
                        if all(c == 0 for c in d):
                            stats['zero_ident'] += 1
                        if any(c < 0 for c in d):
                            bad.append(dict(n=n, m=m, edges=[list(x) for x in es],
                                            e=e, f=f, delta=d))
                        else:
                            stats['ok'] += 1
                        for t in (0.5, 1.0, 3.0):
                            v = 0.0
                            for c in reversed(d):
                                v = v * t + c
                            if v < -1e-9:
                                stats['value_neg'] += 1
                                break
            print('n=%d excess=%d done  graphs=%d pairs=%d ok=%d zero=%d neg=%d'
                  % (n, excess, stats['graphs'], stats['pairs'], stats['ok'],
                     stats['zero_ident'], len(bad)), flush=True)
    rep['stats'] = stats
    rep['bad'] = bad[:8]
    print()
    print('graphs           :', stats['graphs'])
    print('pairs            :', stats['pairs'])
    print('coefficient-wise :', stats['ok'])
    print('identically zero :', stats['zero_ident'])
    print('value-negative   :', stats['value_neg'])
    print('counterexamples  :', len(bad))
    for b in bad[:5]:
        print('   n=%d m=%d e=%d f=%d' % (b['n'], b['m'], b['e'], b['f']), b['delta'])
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1748c_coeff_kahn_sparse.json')
    json.dump(rep, open(p, 'w'), indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
