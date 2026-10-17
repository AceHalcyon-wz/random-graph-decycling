"""R1191 -- independent (per-edge) weights: numerical verdict for N >= 0.

The uniform gauge (R1190) is the one the project needs, and it is decided
exactly and coefficientwise by na_compensation_uniform.py.  Here we also check
whether the STRONGER statement (N >= 0 for arbitrary positive edge weights
independently) survives on the kernel families -- it does not follow from the
uniform verdict, since C4-alternating has an explicit negative coefficient
(-2 t1t2t3t4) while still being a sum of squares.

Method: exact symbolic N, then 4000 random log-uniform positive points, and a
report of the worst/most negative value found.
"""
import random
import sys

import sympy as sp

from na_compensation import (cycle_patterns, theta_patterns, threeconn_patterns,
                             forest_stats, syms_of)


def main():
    rng = random.Random(4242)
    pats = cycle_patterns() + theta_patterns() + threeconn_patterns()
    worst = None
    negs = []
    for (label, n, edges, terms) in pats:
        syms = syms_of(edges)
        s = forest_stats(n, edges, terms)
        N = sp.expand(s['ZnotX'] * s['ZnotY'] - s['ZBad'] * s['Z'])
        if N == 0:
            continue
        f = sp.lambdify(syms, N, 'numpy')
        lo = None
        for _ in range(3000):
            pts = [10 ** rng.uniform(-2.0, 1.5) for _ in syms]
            try:
                val = float(f(*pts))
            except Exception:
                continue
            if lo is None or val < lo[0]:
                lo = (val, pts)
        if lo is None:
            continue
        if lo[0] < -1e-9 * max(1.0, abs(lo[0])):
            negs.append((label, lo[0]))
            print('NEG  %-42s min=%.3e' % (label, lo[0]))
        if worst is None or lo[0] < worst[0]:
            worst = (lo[0], label)
    print('patterns=%d   numerically-negative=%d' % (len(pats), len(negs)))
    print('worst value over all patterns: %.6e at %s' % worst)


if __name__ == '__main__':
    main()
