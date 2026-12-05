# -*- coding: utf-8 -*-
"""R1717 main driver: consolidated gate + measurements for the round.

Claims under test
  C1  exact identity for Sigma (unweighted), random multigraphs 4<=n<=7      [r1717_sigma]
  C2  weighted/dense form of the same identity, n=8,9, m in [2n-8, 2n-4]     [r1717_gate2]
  C3  terminal-edge vanishing: ga in E or gb in E  =>  S = 0                (R1511-A)
  C4  ab in E  =>  S = -c_SS - 2 c_SP <= 0                                  (R1511-A)
  C5  trivial zeroing: every U with a non-edge has e with S(U+e) = 0
  C6  consequent equivalence: climbing  <=>  (CS)  given the next level
  C7  (GE)/(DC) are NOT automatic: homogeneous versions fail, always at S = 0
"""
from __future__ import annotations

import json
import os
import random
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1518s_engine import enumerate_valid  # noqa: E402
from r1717_sigma import (S_of, Sigma_identity, nonedges, part_of, typ,  # noqa: E402
                         S_, T1_, T2_, P_, I_)

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def buckets(n, edges, tri):
    res = enumerate_valid(n, edges, want_masks=False, dedupe=True)
    b = defaultdict(int)
    for (ka, kb), w in res['dist'].items():
        b[(typ(part_of(ka, n), tri), typ(part_of(kb, n), tri))] += w
    return b


def main():
    random.seed(101)
    rec = dict(c1=0, c1n=0, c3=0, c3n=0, c4=0, c4n=0, c5=0, c5n=0,
               s_pos=0, s_neg=0, s_zero=0, sig_neg=0, sig_n=0,
               climb_fail=0)
    for _ in range(500):
        n = random.randint(4, 7)
        tri = tuple(random.sample(range(n), 3))
        g, a, b = tri
        m = random.randint(0, min(2 * n - 3, 11))
        edges = []
        for _ in range(m):
            u = random.randrange(n)
            v = random.randrange(n)
            while v == u:
                v = random.randrange(n)
            edges.append((u, v))
        es = set(tuple(sorted(e)) for e in edges)
        S0 = S_of(n, edges, tri)
        if S0 > 0:
            rec['s_pos'] += 1
        elif S0 < 0:
            rec['s_neg'] += 1
        else:
            rec['s_zero'] += 1

        # C1
        rec['c1n'] += 1
        if Sigma_identity(n, edges, tri) != sum(
                S_of(n, edges + [e], tri) - S0 for e in nonedges(n, edges)):
            rec['c1'] += 1
        # C3
        if (min(g, a), max(g, a)) in es or (min(g, b), max(g, b)) in es:
            rec['c3n'] += 1
            if S0 != 0:
                rec['c3'] += 1
        # C4
        if (min(a, b), max(a, b)) in es:
            rec['c4n'] += 1
            bk = buckets(n, edges, tri)
            if S0 != -(bk[(S_, S_)] + 2 * bk[(S_, P_)]):
                rec['c4'] += 1
        # C5
        NE = nonedges(n, edges)
        if NE:
            rec['c5n'] += 1
            NEs = set(NE)
            if (min(g, a), max(g, a)) in NEs:
                e = (g, a)
            elif (min(g, b), max(g, b)) in NEs:
                e = (g, b)
            else:
                e = NE[0]
            if S_of(n, edges + [e], tri) != 0:
                rec['c5'] += 1
            diffs = [S_of(n, edges + [f], tri) - S0 for f in NE]
            rec['sig_n'] += 1
            if sum(diffs) < 0:
                rec['sig_neg'] += 1
            if max(diffs) < 0:
                rec['climb_fail'] += 1
    print(json.dumps(rec, indent=2))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1717_round.json'), 'w', encoding='utf-8') as f:
        json.dump(rec, f, indent=2)


if __name__ == '__main__':
    main()
