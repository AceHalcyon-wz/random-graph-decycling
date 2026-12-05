# -*- coding: utf-8 -*-
"""R1719-F: is EVERY edge at a (resp. b) a good (GE) edge at level k=2n-m?

Counts, per independent triple with S(U)<0, how many of the a-incident and
b-incident edges satisfy S(U-e) >= S(U).
"""
from __future__ import annotations

import json
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1719d_near_top import sample_min3, triples_of, S_all  # noqa: E402
from r1719b_core_full import cubic  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def run(n, edges, tag, rec):
    tri = triples_of(n)
    S0 = S_all(n, edges, tri)
    Sdel = [S_all(n, [f for j, f in enumerate(edges) if j != k], tri) for k in range(len(edges))]
    adj = np.zeros((n, n), dtype=bool)
    for u, v in edges:
        adj[u, v] = adj[v, u] = True
    t = tri
    indep = (~adj[t[:, 0], t[:, 1]]) & (~adj[t[:, 0], t[:, 2]]) & (~adj[t[:, 1], t[:, 2]])
    idx = np.where(indep & (S0 < 0))[0]
    a_all = a_some = a_none = tot = 0
    b_all = 0
    g_all = g_some = 0
    for i in idx:
        g, a, b = (int(x) for x in tri[i])
        Sv = int(S0[i])
        good = [k for k in range(len(edges)) if int(Sdel[k][i]) >= Sv]
        ea = [k for k in range(len(edges)) if a in edges[k]]
        eb = [k for k in range(len(edges)) if b in edges[k]]
        eg = [k for k in range(len(edges)) if g in edges[k]]
        tot += 1
        a_all += all(k in good for k in ea)
        a_some += any(k in good for k in ea)
        a_none += not any(k in good for k in ea)
        b_all += all(k in good for k in eb)
        g_all += all(k in good for k in eg)
        g_some += any(k in good for k in eg)
    r = dict(tag=tag, n=n, m=len(edges), k=2 * n - len(edges), neg=tot,
             a_all=a_all, a_some=a_some, a_none=a_none, b_all=b_all,
             g_all=g_all, g_some=g_some)
    print(r, flush=True)
    rec.append(r)


def main():
    rng = random.Random(2027)
    rec = []
    for (n, m) in [(10, 15), (11, 17), (12, 19), (13, 21)]:
        run(n, sample_min3(n, m, rng), 'k5', rec)
    for (n, m) in [(12, 18), (14, 23)]:
        run(n, sample_min3(n, m, rng), 'k6/k5', rec)
    for n in (10, 12):
        run(n, cubic(n, rng), 'cubic', rec)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1719f_all_a.json'), 'w', encoding='utf-8') as f:
        json.dump(rec, f, indent=2, default=str)


if __name__ == '__main__':
    main()
