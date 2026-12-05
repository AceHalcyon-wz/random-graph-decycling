# -*- coding: utf-8 -*-
"""R2143-A: quotient-form identity at n=5 (sampled graphs, all ordered triples).

Scaling gate for R2141-A: 100 labelled graphs on 5 vertices with m in {6,7,8}
(random, seed 20261101) x all 60 ordered triples -> compare
    Z_{H/uv} Z_{H/vw} - Z_{H/uvw} Z_H   vs   the five-class Delta.
"""
import sys
import random
from itertools import combinations
sys.path.insert(0, '.')
from r2141_quotient import poly, ident_map, pmul, padd, delta_five

random.seed(20261101)
edges5 = list(combinations(range(5), 2))
cases = 0
bad = 0
for trial in range(100):
    m = random.choice([6, 7, 8])
    E = random.sample(edges5, m)
    for u in range(5):
        for v in range(5):
            if u == v:
                continue
            for w in range(5):
                if w in (u, v):
                    continue
                P0 = poly(5, E)
                P1 = poly(5, E, ident_map(5, [(u, v)]))
                P2 = poly(5, E, ident_map(5, [(v, w)]))
                P3 = poly(5, E, ident_map(5, [(u, v), (v, w)]))
                lhs = padd(pmul(P1, P2), pmul(P3, P0), -1)
                rhs = delta_five(5, E, u, v, w)
                cases += 1
                if lhs != rhs:
                    bad += 1
                    if bad <= 3:
                        print('MISMATCH', E, (u, v, w))
    if trial % 10 == 0:
        print('progress', trial, 'cases', cases, 'mismatch', bad, flush=True)
print(f'n=5 sampled: cases={cases} mismatches={bad}')
