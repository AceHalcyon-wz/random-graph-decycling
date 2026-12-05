# -*- coding: utf-8 -*-
"""R1741: minimal carrier for the level-(3,2) inequality  c_SI <= c_neg .

Tests a list of candidate sufficient inequalities on the full k=5 residual domain
and reports which ones hold universally.  Goal: replace the 5-term sum by a
smaller, structurally cleaner carrier (ideally a single type or a same-layer pair).
"""
from __future__ import annotations
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid
from r1740_k5_layers import unpack, ty, sample_k5

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')

NEG = {('T1', 'T2'), ('P', 'S'), ('P', 'T1'), ('P', 'T2'), ('P', 'P')}


def buckets(n, states, g, a, b):
    B = {}
    for (PA, PB, cA, cB, w) in states:
        if cA + cB != 5:
            continue
        k = (cA, cB) + (ty(PA, g, a, b), ty(PB, g, a, b))
        B[k] = B.get(k, 0) + w
    return B


def get(B, cA, cB, tx, tyy):
    return B.get((cA, cB, tx, tyy), 0)


def main():
    rng = random.Random(4242)
    names = ['SI32<=T1T2_32', 'SI32<=P32', 'SI32<=T1T2_23', 'SI32<=P23',
             'SI32<=PP32+PT32', 'SI32<=T1T2_32+P32', 'SI32<=SI41',
             'SI32<=T1T2_32+T1T2_23', 'SI32<=neg32', 'SI32<=neg32+neg23']
    hold = {k: 0 for k in names}
    tot = 0
    for n in (10, 11, 12):
        for _ in range(3):
            es = sample_k5(n, rng)
            if es is None:
                continue
            states = unpack(n, enumerate_valid(n, es, want_masks=False, dedupe=True)['dist'])
            adj = [[False] * n for _ in range(n)]
            for (u, v) in es:
                adj[u][v] = adj[v][u] = True
            tri = [(g, a, b) for g in range(n) for a in range(g + 1, n)
                   for b in range(a + 1, n)
                   if not (adj[g][a] or adj[g][b] or adj[a][b])]
            for (g, a, b) in tri:
                B = buckets(n, states, g, a, b)
                si32 = get(B, 3, 2, 'S', 'I')
                pp32 = get(B, 3, 2, 'P', 'P')
                pt32 = get(B, 3, 2, 'P', 'T1') + get(B, 3, 2, 'P', 'T2')
                p32 = sum(get(B, 3, 2, 'P', t) for t in ('S', 'T1', 'T2', 'P'))
                t132 = get(B, 3, 2, 'T1', 'T2')
                t123 = get(B, 2, 3, 'T1', 'T2')
                p23 = sum(get(B, 2, 3, 'P', t) for t in ('S', 'T1', 'T2', 'P'))
                si41 = get(B, 4, 1, 'S', 'I')
                neg32 = t132 + p32
                neg23 = t123 + p23
                tot += 1
                tests = [si32 <= t132, si32 <= p32, si32 <= t123, si32 <= p23,
                         si32 <= pp32 + pt32, si32 <= t132 + p32, si32 <= si41,
                         si32 <= t132 + t123, si32 <= neg32, si32 <= neg32 + neg23]
                for k, ok in zip(names, tests):
                    hold[k] += ok
        print('n=%d cum cases %d' % (n, tot), flush=True)
    print('carrier census over %d level-5 triples:' % tot)
    for k in names:
        print('   %-24s %d / %d' % (k, hold[k], tot))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(tot=tot, hold=hold), open(os.path.join(OUT, 'r1741_carrier.json'), 'w'),
              indent=1)


if __name__ == '__main__':
    main()
