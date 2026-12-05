#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""r1518v_anchors.py -- hand-computed anchor graphs for R1518-A verification.

Every entry was computed BY HAND from the definitions before running the
engines (see the 'why' field for the hand derivation sketch).  The engines are
then required to reproduce these integers exactly.  Several anchors are also
targeted instances for the reductions of task-3.

Conventions: vertices are 0..n-1; terminals are (g,a,b); edges are labelled
(parallel edges are distinct list entries).
"""

ANCHORS = [
    dict(name='empty_n3', n=3, edges=[], terms=(0, 1, 2), hand=0,
         why='only colouring (A=B=empty) has (tA,tB)=(S,S), eta=0'),
    dict(name='empty_n5_isolated', n=5, edges=[], terms=(0, 1, 2), hand=0,
         why='isolated vertices do not matter; only legal colouring (S,S)'),
    dict(name='single_ga', n=3, edges=[(0, 1)], terms=(0, 1, 2), hand=0,
         why='colourings (T1,S) and (S,T1): eta=0 each'),
    dict(name='single_ab', n=3, edges=[(1, 2)], terms=(0, 1, 2), hand=-1,
         why='edge in A -> (P,S) eta=-1; edge in B -> (S,P) eta=0'),
    dict(name='single_ab_extra_isolated', n=4, edges=[(1, 2)],
         terms=(0, 1, 2), hand=-1,
         why='same as single_ab, an extra isolated non-terminal vertex is inert'),
    dict(name='double_parallel_ab', n=3, edges=[(1, 2), (1, 2)],
         terms=(0, 1, 2), hand=-2,
         why='same-colour parallels form a 2-cycle, illegal; two splits '
             'both give (P,P) eta=-1'),
    dict(name='three_parallel_ab', n=3, edges=[(1, 2), (1, 2), (1, 2)],
         terms=(0, 1, 2), hand=0,
         why='each colour may carry at most one of the 3 parallels -> no legal '
             'colouring at all, empty sum = 0'),
    dict(name='triangle_gab', n=3,
         edges=[(0, 1), (0, 2), (1, 2)], terms=(0, 1, 2), hand=0,
         why='6 legal colourings: |A|=1 gives (T1,I),(T2,I),(P,I); |A|=2 '
             'gives (I,T1),(I,T2),(I,P); none of (S,I),(T1,T2),(P,!=I) '
             'occurs, so eta=0 for all'),
    dict(name='triangle_ab_iso_g', n=4,
         edges=[(1, 2), (1, 3), (2, 3)], terms=(0, 1, 2), hand=-4,
         why='g isolated; 6 legal colourings = the 3 complementary 1/2 edge '
             'splits of triangle a-b-3, each ordered both ways. Split '
             '{ab}|{a3,b3}: (P,P) twice, eta=-1 each; split {a3}|{ab,b3}: '
             '(S,P) 0 and (P,S) -1; split {b3}|{ab,a3}: (S,P) 0 and (P,S) '
             '-1. Total -2-2 = -4'),
    dict(name='c4_g_a_v_b', n=4,
         edges=[(0, 1), (1, 2), (2, 3), (3, 0)], terms=(0, 1, 3), hand=0,
         why='14 legal colourings (only A=all edges and A=empty are illegal). '
             'Ordered buckets: (S,I) twice, (T1,T2) twice, (T2,T1) twice, and '
             '(T1,I),(T2,I),(P,I),(I,S),(I,T1),(I,T2),(I,P) once each. Only '
             '(S,I) is +1 and only (T1,T2) is -1, so S = 2-2 = 0'),
    dict(name='k4_term_gab', n=4,
         edges=[(i, j) for i in range(4) for j in range(i + 1, 4)],
         terms=(0, 1, 2), hand=0,
         why='m=2n-2 forces both colour classes to be spanning trees, so '
             '(tA,tB)=(I,I), eta=0 for every legal colouring'),
    dict(name='diamond_share_ab_iso_g', n=5,
         edges=[(1, 2), (1, 3), (2, 3), (1, 4), (2, 4)], terms=(0, 1, 2),
         hand=-12,
         why='two triangles sharing ab, plus isolated terminal g (so B can '
             'never connect g and tB is never I). Hand count of the 16 legal '
             'colourings by ordered bucket: (P,P) 8 (eta -1 each), (P,S) 4 '
             '(eta -1 each), (S,P) 4 (eta 0) -> S = -8-4 = -12'),
    dict(name='two_triangles_share_ga', n=4,
         edges=[(0, 1), (0, 2), (1, 2), (0, 3), (1, 3)], terms=(0, 1, 2),
         hand=0,
         why='diamond graph (triangles g-a-b and g-a-3, edge ga shared): 16 '
             'legal colourings with ordered buckets (T1,I),(T2,I),(P,I) twice '
             'each, (I,T1),(I,T2),(I,P) twice each and (I,I) four times; no '
             '(S,I), (T1,T2) or (P,!=I) bucket occurs, hence eta=0 for every '
             'legal colouring'),
    dict(name='k23_left_ga_right_b', n=5,
         edges=[(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)],
         terms=(0, 1, 2), hand=0,
         why='K_{2,3}, terminals g,a in the size-2 part, b in the size-3 '
             'part. 44 legal colourings with ordered buckets 4 each of '
             '(S,I),(T1,I),(T2,I),(P,I),(T2,P),(P,T2),(I,S),(I,T1),(I,T2),'
             '(I,P) and (I,I); only (S,I) is +1 (4 colourings) and only '
             '(P,T2) is -1 (4 colourings), so S = 4-4 = 0'),
    dict(name='path_a_v_b_iso_g', n=4,
         edges=[(1, 2), (2, 3)], terms=(0, 1, 3), hand=-1,
         why='only A={a-v,b-v} gives (P,S) eta=-1; other 3 colourings eta=0'),
    dict(name='ga_plus_double_ab', n=3,
         edges=[(0, 1), (1, 2), (1, 2)], terms=(0, 1, 2), hand=0,
         why='two ab parallels must be split; for both splits the ga edge makes '
             'the class without it (I) or (P,S)/(P,P): all eta=0'),
    # --- targeted instances of the three R1518-A reductions ---
    dict(name='deg2_triangle', n=4,
         edges=[(1, 2), (3, 1), (3, 2)], terms=(0, 1, 2), hand=-4,
         why='targeted deg-2 elimination: g isolated, a=1,b=2,z=3; U-z is the '
             'single ab edge (S=-1) and (U-z)+ab is the double ab parallel '
             '(S=-2), so 2*(-1)+(-2)=-4; direct count: 6 legal colourings, '
             '4 x eta=-1 -> -4'),
    dict(name='leaf_ab_w', n=4,
         edges=[(1, 2), (1, 3)], terms=(0, 1, 2), hand=-2,
         why='targeted leaf trim: w=3 is a non-terminal leaf at a; U-w is the '
             'single ab edge (S=-1), so 2*(-1)=-2; direct count: 2 legal '
             'colourings with eta=-1'),
]