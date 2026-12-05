# -*- coding: utf-8 -*-
"""R1780: the refined kernel table K'(tau+,sigma) and the diametric bottleneck.

K'(x,s) = l(x)m(s) + m(x)l(s) - alpha(s) - alpha(x),
l = 1[u≁v], m = 1[v≁w], alpha = 1[all separate].

Claim: K' >= 0 except K'(D,A) = K'(A,D) = -1.
Consequence: (H2) = [positive mass] - cw2[*,D]cnt[A] - cw2[*,A]cnt[D],
so (H2) >= 0 is exactly a dominance of the two diametric pair counts.

usage: python research/r1780_kernel_table.py
"""
from __future__ import annotations
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1779_refined_h2 import lflag, mflag, aflag  # noqa: E402

TYPES = ['A', 'B', 'Bp', 'E', 'D']


def Kp(x, s):
    return lflag(x) * mflag(s) + mflag(x) * lflag(s) - aflag(s) - aflag(x)


def main():
    print('K\' table (rows tau+, cols sigma):')
    print('      ' + '  '.join('%3s' % s for s in TYPES))
    bad = []
    for x in TYPES:
        row = [Kp(x, s) for s in TYPES]
        print('  %-3s ' % x + '  '.join('%3d' % v for v in row))
        for s, v in zip(TYPES, row):
            if v < 0:
                bad.append((x, s, v))
    print('negative entries:', bad)
    pos_min = min(v for x in TYPES for s in TYPES if Kp(x, s) > 0)
    print('min positive entry:', pos_min)
    print('zero entries:', [(x, s) for x in TYPES for s in TYPES if Kp(x, s) == 0])
    OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       'decycling_results', 'finiten')
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, 'r1780_kernel_table.json')
    with open(p, 'w', encoding='utf-8') as f:
        json.dump(dict(table={x: {s: Kp(x, s) for s in TYPES} for x in TYPES},
                       negative=bad, min_positive=pos_min), f, indent=1)
    print('saved ->', p)


if __name__ == '__main__':
    main()
