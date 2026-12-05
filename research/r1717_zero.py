# -*- coding: utf-8 -*-
"""R1717-B gate: (i) S(U)=0 whenever ga or gb is an edge (R1511-A);
(ii) hence exists a non-edge e with S(U+e)=0 for every U with a non-edge;
(iii) hence climbing  <=>  S(U)<=0  (given the next level).
"""
from __future__ import annotations

import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1717_sigma import S_of, nonedges  # noqa: E402


def main():
    random.seed(17)
    n_ga = 0
    bad_ga = 0
    bad_gb = 0
    n_zero = 0
    bad_zero = 0
    for _ in range(600):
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
        S0 = S_of(n, edges, tri)
        # (i) terminal-edge vanishing
        if (g, a) in [tuple(sorted(e)) for e in edges] or (a, g) in edges:
            n_ga += 1
            if S0 != 0:
                bad_ga += 1
        if (g, b) in [tuple(sorted(e)) for e in edges] or (b, g) in edges:
            if S0 != 0:
                bad_gb += 1
        # (ii) trivial zeroing
        NE = nonedges(n, edges)
        if NE:
            n_zero += 1
            NEs = set(NE)
            if (min(g, a), max(g, a)) in NEs:
                cand = [(g, a)]
            elif (min(g, b), max(g, b)) in NEs:
                cand = [(g, b)]
            else:
                cand = [NE[0]]
            ok = all(S_of(n, edges + [e], tri) == 0 for e in cand)
            if not ok:
                bad_zero += 1
                if bad_zero <= 5:
                    print("ZERO FAIL n=%d edges=%s tri=%s e=%s S=%d Szero=%d"
                          % (n, edges, tri, cand[0], S0, S_of(n, edges + [cand[0]], tri)))
    print("instances with ga in E: %d, violations: %d" % (n_ga, bad_ga))
    print("instances with gb in E violations: %d" % bad_gb)
    print("trivial-zeroing tests: %d, failures: %d" % (n_zero, bad_zero))


if __name__ == '__main__':
    main()
