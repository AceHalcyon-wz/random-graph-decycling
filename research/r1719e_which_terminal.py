# -*- coding: utf-8 -*-
"""R1719-E: which terminal-incident edge is a good (GE) edge?

For every independent triple with S(U) < 0 we record whether the good set
{ e : S(U-e) >= S(U) } contains an edge incident to gamma, to a, to b.
"""
from __future__ import annotations

import json
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid  # noqa: E402
from r1719d_near_top import sample_min3, triples_of, S_all  # noqa: E402
from r1719b_core_full import cubic  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def analyse(n, edges, label, rec):
    tri = triples_of(n)
    S0 = S_all(n, edges, tri)
    Sdel = [S_all(n, [f for j, f in enumerate(edges) if j != k], tri) for k in range(len(edges))]
    adj = np.zeros((n, n), dtype=bool)
    for u, v in edges:
        adj[u, v] = adj[v, u] = True
    t = tri
    indep = (~adj[t[:, 0], t[:, 1]]) & (~adj[t[:, 0], t[:, 2]]) & (~adj[t[:, 1], t[:, 2]])
    idx = np.where(indep & (S0 < 0))[0]
    cg = ca = cb = tot = 0
    for i in idx:
        g, a, b = (int(x) for x in tri[i])
        Sv = int(S0[i])
        good = [k for k in range(len(edges)) if int(Sdel[k][i]) >= Sv]
        tot += 1
        cg += any(g in edges[k] for k in good)
        ca += any(a in edges[k] for k in good)
        cb += any(b in edges[k] for k in good)
    r = dict(label=label, n=n, m=len(edges), k=2 * n - len(edges), neg=tot,
             good_at_gamma=cg, good_at_a=ca, good_at_b=cb)
    print(r, flush=True)
    rec.append(r)


def main():
    rng = random.Random(777)
    rec = []
    for (n, m) in [(10, 15), (11, 17), (12, 19), (12, 18)]:
        analyse(n, sample_min3(n, m, rng), 'dense', rec)
    for n in (10, 12, 14):
        analyse(n, cubic(n, rng), 'cubic', rec)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1719e_terminal.json'), 'w', encoding='utf-8') as f:
        json.dump(rec, f, indent=2, default=str)


if __name__ == '__main__':
    main()
