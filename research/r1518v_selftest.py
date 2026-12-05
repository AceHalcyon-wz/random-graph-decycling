#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""r1518v_selftest.py -- quick check of the two engines against hand anchors
and the targeted reduction instances.  Run from the repo root:

    python research/r1518v_selftest.py
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from r1518v_core import (Graph, add_edge, remove_vertex, remove_edge,
                         solve_bitmask, solve_dfs,
                         check_bucket_colour_swap_symmetry,
                         TYPE_NAMES)
from r1518v_anchors import ANCHORS


def as_graph(spec):
    return Graph(spec['n'], spec['edges'], *spec['terms'])


def main():
    bad = 0
    print('=== hand anchors ===')
    for spec in ANCHORS:
        G = as_graph(spec)
        s1, b1, l1 = solve_bitmask(G)
        s2, b2, l2 = solve_dfs(G)
        sym = check_bucket_colour_swap_symmetry(b2)
        ok = (s1 == spec['hand'] and s2 == spec['hand']
              and b1 == b2 and l1 == l2 and not sym)
        if not ok:
            bad += 1
        print('%-28s hand=%4d  bitmask=%4d  dfs=%4d  legal=%3d  buckets_ok=%s '
              'sym_ok=%s  %s'
              % (spec['name'], spec['hand'], s1, s2, l2, b1 == b2,
                 not sym, 'OK' if ok else 'MISMATCH'))
        if not ok:
            print('   spec = %r' % (spec,))
            print('   buckets bitmask = %r' % (b1,))
            print('   buckets dfs     = %r' % (b2,))

    print()
    print('=== targeted reduction instances ===')
    # deg-2 elimination on deg2_triangle
    G = as_graph([a for a in ANCHORS if a['name'] == 'deg2_triangle'][0])
    z = 3
    lhs = solve_dfs(G)[0]
    H = remove_vertex(G, z)
    x, y = H.a, H.b
    Gp = add_edge(H, x, y)
    rhs = 2 * solve_dfs(H)[0] + solve_dfs(Gp)[0]
    print('A1 deg2_triangle: S(U)=%d  2*S(U-z)+S((U-z)+ab)= %d + %d = %d  %s'
          % (lhs, 2 * solve_dfs(H)[0], solve_dfs(Gp)[0], rhs,
             'OK' if lhs == rhs else 'MISMATCH'))

    # leaf trim on leaf_ab_w
    G = as_graph([a for a in ANCHORS if a['name'] == 'leaf_ab_w'][0])
    lhs = solve_dfs(G)[0]
    hidden = [a for a in ANCHORS if a['name'] == 'leaf_ab_w'][0]
    # w = 3 in this spec
    H = remove_vertex(G, 3)
    rhs = 2 * solve_dfs(H)[0]
    print('A2 leaf_ab_w: S(U)=%d  2*S(U-w)=2*%d=%d  %s'
          % (lhs, solve_dfs(H)[0], rhs, 'OK' if lhs == rhs else 'MISMATCH'))

    # terminal edge ab: single_ab and double_parallel_ab
    for name in ('single_ab', 'double_parallel_ab', 'deg2_triangle'):
        G = as_graph([a for a in ANCHORS if a['name'] == name][0])
        idx = next(i for i, e in enumerate(G.edges)
                   if {e[0], e[1]} == {G.a, G.b})
        lhs = solve_dfs(G)[0]
        G2 = remove_edge(G, idx)
        s2, b2, _ = solve_dfs(G2)
        css = b2.get((0, 0), 0)
        csp = b2.get((0, 3), 0)
        rhs = -css - 2 * csp
        print('A3 ab-edge %-20s S(U)=%3d  -c_SS-2c_SP= -%d-2*%d = %3d  %s'
              % (name, lhs, css, csp, rhs, 'OK' if lhs == rhs else 'MISMATCH'))

    # terminal edge ga: single_ga, triangle_gab, two_triangles_share_ga
    for name in ('single_ga', 'triangle_gab', 'two_triangles_share_ga'):
        G = as_graph([a for a in ANCHORS if a['name'] == name][0])
        print('A3 ga-edge %-24s S(U)=%d  %s'
              % (name, solve_dfs(G)[0],
                 'OK' if solve_dfs(G)[0] == 0 else 'MISMATCH'))

    print()
    print('anchor mismatches:', bad)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())