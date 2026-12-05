# -*- coding: utf-8 -*-
"""R1720-B: stress test of the coefficientwise Pluecker inequality.

Claim under test (stronger than Kahn k=2, implies it for every t >= 0):
    Delta_{ef}(t) := z_10 z_01 - z_00 z_11  >=_coeff  0 .
Also records the closed form on cycles (Delta = [t(1+t)]^{L-2}).
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1720a_plucker import zS, pmul, psub, is_forest  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def delta(n, edges, e, f):
    z00 = zS(n, edges, {e, f}, set())
    z10 = zS(n, edges, {f}, {e})
    z01 = zS(n, edges, {e}, {f})
    z11 = zS(n, edges, set(), {e, f})
    return psub(pmul(z10, z01), pmul(z00, z11))


def main():
    rng = random.Random(99)
    bad = []
    tot = 0
    # cycles: closed form check
    print("cycles:")
    for L in range(3, 9):
        edges = [(i, (i + 1) % L) for i in range(L)]
        d = delta(L, edges, 0, 2 % L)
        # predicted [t(1+t)]^{L-2}
        pred = [1]
        for _ in range(L - 2):
            pred = pmul(pred, [0, 1, 1])
        print("  C%d  Delta=%s  [t(1+t)]^{%d}=%s  %s"
              % (L, d, L - 2, pred, "OK" if d == pred else "MISMATCH"))
    # random multigraphs
    for _ in range(220):
        n = rng.randint(4, 7)
        m = rng.randint(3, min(12, n * (n - 1) // 2 + 2))
        edges = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            edges.append((u, v))
        e, f = sorted(rng.sample(range(m), 2))
        d = delta(n, edges, e, f)
        tot += 1
        if any(c < 0 for c in d):
            bad.append(dict(n=n, m=m, edges=edges, e=e, f=f, delta=d))
    print("\nrandom multigraphs: %d tested, %d with a negative coefficient" % (tot, len(bad)))
    for b in bad[:6]:
        print("  NEG n=%d m=%d e=%d f=%d delta=%s" % (b['n'], b['m'], b['e'], b['f'], b['delta']))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1720b_plucker_stress.json'), 'w', encoding='utf-8') as fh:
        json.dump(dict(tested=tot, bad=bad), fh, indent=2)


if __name__ == '__main__':
    main()
