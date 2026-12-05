# -*- coding: utf-8 -*-
"""R1739 (queue head): level-5 graded structure of S(U;g,a,b).

At m = 2n-5 every valid 2-colouring has c_A + c_B = 5, so
    S = a*x^4 y + b*x^3 y^2 + c*x^2 y^3   (evaluated at x=y=1),
with
    a = sum of eta over colourings with (c_A,c_B) = (4,1),
    b = ... (3,2),   c = ... (2,3),
and the layer (1,4) contributes 0 (c_A = 1 forces t_A = I, eta = 0).
(m=2n-4, the closed layer, had only two layers and the shape theorem a = -c.)

This script computes (a,b,c) exactly for many m=2n-5 instances and looks for
exact relations -- the level-5 analogue of the shape theorem R1590-B.
"""
from __future__ import annotations
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid, TYPES, eta_of

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def canon(p):
    lab = {}
    out = []
    for x in p:
        if x not in lab:
            lab[x] = len(lab)
        out.append(lab[x])
    return tuple(out)


def graded(n, edges, g, a, b, maxstates=400000):
    """returns (a,b,c,d4) graded eta sums, or None if too big."""
    res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    dist = res['dist']
    if not dist:
        return None
    out = {0: 0, 1: 0, 2: 0, 3: 0, 4: 0, 5: 0, 6: 0}
    for (ka, kb), w in dist.items():
        PA = [(ka >> (4 * v)) & 15 for v in range(n)]
        PB = [(kb >> (4 * v)) & 15 for v in range(n)]
        cA = len(set(PA))
        cB = len(set(PB))
        if cA + cB != 5:
            continue
        # types
        def ty(P):
            if P[g] == P[a] and P[g] == P[b]:
                return 4
            if P[g] == P[a]:
                return 1
            if P[g] == P[b]:
                return 2
            if P[a] == P[b]:
                return 3
            return 0
        e = eta_of(ty(PA), ty(PB))
        if e:
            out[cA] = out.get(cA, 0) + e * w
    return out


def sample_k5(n, rng, tries=4000, mintarget=3):
    m = 2 * n - 5
    for _ in range(tries):
        es = set()
        while len(es) < m:
            u, v = rng.randrange(n), rng.randrange(n)
            if u != v:
                es.add((min(u, v), max(u, v)))
        d = [0] * n
        for (u, v) in es:
            d[u] += 1
            d[v] += 1
        if min(d) >= mintarget:
            return sorted(es)
    return None


def main():
    rng = random.Random(2810)
    rows = []
    rel = {'a_eq_neg_c': 0, 'a_plus_c': 0, 'b_le_0': 0, 'a_le_0': 0, 'S_le_0': 0, 'tot': 0}
    for n in (8, 9, 10):
        for _ in range(6):
            es = sample_k5(n, rng)
            if es is None:
                continue
            adj = [[False] * n for _ in range(n)]
            for (u, v) in es:
                adj[u][v] = adj[v][u] = True
            for g in range(n):
                for a2 in range(g + 1, n):
                    for b2 in range(a2 + 1, n):
                        if adj[g][a2] or adj[g][b2] or adj[a2][b2]:
                            continue
                        r = graded(n, es, g, a2, b2)
                        if r is None:
                            continue
                        a_, b_, c_ = r.get(4, 0), r.get(3, 0), r.get(2, 0)
                        S = a_ + b_ + c_
                        rel['tot'] += 1
                        rel['a_eq_neg_c'] += (a_ == -c_)
                        rel['a_plus_c'] += (a_ + c_ == 0)
                        rel['b_le_0'] += (b_ <= 0)
                        rel['a_le_0'] += (a_ <= 0)
                        rel['S_le_0'] += (S <= 0)
                        if len(rows) < 40:
                            rows.append(dict(n=n, g=g, a=a2, b=b2, la4=a_, la3=b_,
                                             la2=c_, S=S))
        print('n=%d done, cases %d' % (n, rel['tot']), flush=True)
    print('level-5 census: cases %d' % rel['tot'])
    print('  a == -c : %d ; a+c==0 : %d ; b<=0 : %d ; a<=0 : %d ; S<=0 : %d'
          % (rel['a_eq_neg_c'], rel['a_plus_c'], rel['b_le_0'], rel['a_le_0'],
             rel['S_le_0']))
    for r in rows[:20]:
        print('   n=%d g=%d a=%d b=%d | la4=%d la3=%d la2=%d S=%d'
              % (r['n'], r['g'], r['a'], r['b'], r['la4'], r['la3'], r['la2'], r['S']))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(rel=rel, rows=rows), open(os.path.join(OUT, 'r1739_k5.json'), 'w'),
              indent=1, default=str)


if __name__ == '__main__':
    main()
