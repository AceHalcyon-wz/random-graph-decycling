# -*- coding: utf-8 -*-
"""R1722-B: does log-submodularity of the minor lattice hold up to k = 5, 6?

Equivalently: is the pmf  S -> z_S  of the edge-indicator vector of the arboreal
gas log-submodular on every cube {0,1}^F?  For a set function, submodularity of
log f is equivalent to the 2-face inequalities

    z_S * z_{S u {i,j}}  <=  z_{S u i} * z_{S u j}      (S subset F, i,j in F\\S),

tested coefficientwise in t.  k = 2 is exactly Kahn.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1722a_lattice_lsm import z_S  # noqa: E402
from r1720a_plucker import pmul, psub  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def face_violations(n, edges, F, k):
    zs = {}
    for r in range(k + 1):
        for S in itertools.combinations(range(k), r):
            zs[frozenset(S)] = z_S(n, edges, F, set(S))
    viol = []
    for S in zs:
        rest = [i for i in range(k) if i not in S]
        for i, j in itertools.combinations(rest, 2):
            A = S
            B = S | {i, j}
            C = S | {i}
            D = S | {j}
            lhs = pmul(zs[frozenset(A)], zs[frozenset(B)])
            rhs = pmul(zs[frozenset(C)], zs[frozenset(D)])
            d = psub(lhs, rhs)          # submodularity wants d <= 0
            if any(c > 0 for c in d):
                viol.append((sorted(A), i, j, d))
    return viol


def main():
    rng = random.Random(31)
    tests = [("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
             ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
             ("W4", 5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (2, 3), (3, 4), (4, 1)]),
             ("Q3", 8, [(v, v ^ (1 << k)) for v in range(8) for k in range(3) if v < (v ^ (1 << k))])]
    for _ in range(10):
        n = rng.randint(5, 7)
        m = rng.randint(7, 11)
        edges = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            edges.append((u, v))
        tests.append(("rand", n, edges))

    rec = []
    for (tag, n, edges) in tests:
        line = ["%-6s n=%d m=%2d" % (tag, n, len(edges))]
        for k in (2, 3, 4, 5, 6):
            if len(edges) < k:
                line.append("k=%d skip" % k)
                continue
            Fs = list(itertools.combinations(range(len(edges)), k))
            rng.shuffle(Fs)
            Fs = Fs[:4]
            nv = 0
            tot = 0
            worst = None
            for F in Fs:
                v = face_violations(n, edges, list(F), k)
                tot += 1
                nv += len(v)
                if v and (worst is None or len(v) > len(worst[1])):
                    worst = (F, v)
            line.append("k=%d:%d/%d" % (k, nv, tot))
            if worst:
                F, v = worst
                line.append("   F=%s S=%s i=%d j=%d  %s" % (F, v[0][0], v[0][1], v[0][2], v[0][3]))
        print("  ".join(line), flush=True)
        rec.append(line)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1722b_cube.json'), 'w', encoding='utf-8') as fh:
        json.dump(rec, fh, indent=2, default=str)


if __name__ == '__main__':
    main()
