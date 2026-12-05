# -*- coding: utf-8 -*-
"""R2169-A: factorisation inventory at the SP boundary.

Graphs: diamond = K4 minus one edge (series-parallel), K4 (non-SP),
K4 with one edge subdivided (non-SP, K4 minor), and K_{3,3} (non-SP).
For every ordered terminal triple compute T_c, test coefficientwise nonneg,
and print the factorisation (irreducible factors with multiplicities).
"""
import sys, itertools
import sympy as sp

sys.path.insert(0, '.')
from r2163_twosum_tree import classes, zp, tc_from_classes

t = sp.symbols('t')


def run(name, n, E):
    print('===', name, 'n=%d m=%d' % (n, len(E)))
    seen = {}
    bad = 0
    for tr in itertools.permutations(range(n), 3):
        Zc, C = classes(n, E, *tr)
        Tc = sp.expand(tc_from_classes(C, t))
        if Tc == 0:
            key = 'ZERO'
        else:
            fl = sp.factor_list(Tc)
            key = str(fl[0]) + '  const=' + str(fl[1])
        seen[key] = seen.get(key, 0) + 1
        if any(c < 0 for c in sp.Poly(Tc, t).all_coeffs()):
            bad += 1
    print(' distinct factorisation types:', len(seen), ' negative triples:', bad)
    for k, v in sorted(seen.items(), key=lambda kv: -kv[1]):
        print('  x%d  %s' % (v, k))


if __name__ == '__main__':
    # diamond: vertices 0,1,2,3 ; edges all except (2,3)
    run('diamond(K4-e)', 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)])
    run('K4', 4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    # K4 with edge (2,3) subdivided by vertex 4
    run('K4+e23sub', 5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (4, 3)])
    run('K33', 6, [(i, 3 + j) for i in range(3) for j in range(3)])
    run('W4', 5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)])
