# -*- coding: utf-8 -*-
"""R2394 mechanism: localize WHY det(I-W) != LS.

det(I-W) = exp(-sum_L tr(W^L)/L) expands over vertex-disjoint collections of
non-backtracking closed walks (permutation cycles in X-space).  The generalized
loop series LS = sum_Gamma W(Gamma) allows Gamma with degree>=3 branch vertices
(edge subsets with deg != 1).  Hypothesis: det(I-W) equals the L1 layer
(= sum over Gamma with all degrees exactly 0 or 2, i.e. disjoint simple cycles)
and the whole residual LS-det(I-W) is the L2 branched layer.

Test on K4, Theta222, C6 at lam in {1,2,5,20}: compute
    L1 = sum_{Gamma: maxdeg<=2} W(Gamma)
    L2 = sum_{Gamma: maxdeg>=3} W(Gamma)
    LS = L1 + L2   (exact, from Ztilde/Z_B)
    D  = det(I-W)
and report  D-1, L1-1, L2, D-L1.
If D-1 == L1-1 then the Fredholm determinant captures exactly the unbranched
layer and the missing carrier is the branched (degree>=3) exterior/Schur layer.
"""
import os
import sys
import json

import sympy as sp
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r2393_core as K
import r2394_fredholm_schur as F

mp.mp.dps = 60
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), 'decycling_results', 'finiten',
    'r2394_mechanism.json')
LAMV = (1, 2, 5, 20)


def main():
    out = {'meta': {'claim': 'det(I-W)-1 vs L1-1 (unbranched) vs L2 (branched)',
                    'no_cavity_inputs': True}, 'rows': [], 'summary': {}}

    for name, (n, E) in F.graphs().items():
        adj = K.adj_of(n, E)
        zt = K.poly_from_coeffs(K.coeffs_E1(n, E)).as_expr()
        for lam in LAMV:
            S, idx, msg, it, diff = K.bp_complete(adj, lam, seed=0)
            g = K.gauge(adj, E, lam, S, idx, msg)
            lw, Elist = K.loop_weights(adj, E, g)
            L1 = mp.mpf(0)
            L2 = mp.mpf(0)
            for mask, W in lw.items():
                deg = K.deg_profile(Elist, n, mask)
                if deg and max(deg) >= 3:
                    L2 += W
                else:
                    L1 += W
            ztv = mp.mpf(str(sp.N(zt.subs(K.LAM, lam), 60)))
            LS = ztv / g['ZB']
            Wmat, _ = F.build_wmat(n, E, g, 'correct')
            D = mp.det(mp.eye(Wmat.rows) - Wmat)
            row = {'graph': name, 'lambda': lam,
                   'LS': mp.nstr(LS, 18), 'L1': mp.nstr(L1, 18),
                   'L2': mp.nstr(L2, 18), 'det': mp.nstr(D, 18),
                   'LS_minus_L1_plus_L2': mp.nstr(LS - (L1 + L2), 8),
                   'det_minus_L1': mp.nstr(D - L1, 8),
                   'LS_minus_det': mp.nstr(LS - D, 8)}
            out['rows'].append(row)
            print('[%s] lam=%2d L1=%s L2=%s det=%s det-L1=%s LS-det=%s'
                  % (name, lam, mp.nstr(L1, 8), mp.nstr(L2, 8), mp.nstr(D, 8),
                     mp.nstr(D - L1, 4), mp.nstr(LS - D, 4)), flush=True)

    all_exact = all(abs(mp.mpf(r['LS_minus_L1_plus_L2'])) < mp.mpf('1e-30')
                    for r in out['rows'])
    det_is_L1 = all(abs(mp.mpf(r['det_minus_L1'])) < mp.mpf('1e-8')
                    for r in out['rows'])
    out['summary'] = {
        'LS_equals_L1_plus_L2_exact': bool(all_exact),
        'det_equals_L1': bool(det_is_L1),
        'max_abs_det_minus_L1': max(mp.nstr(abs(mp.mpf(r['det_minus_L1'])), 6)
                                    for r in out['rows']),
        'verdict': ('det(I-W) = L1 exactly: the Fredholm determinant carries '
                    'ONLY the unbranched layer; residual = L2 branched loops'
                    if det_is_L1 else
                    'det(I-W) differs from L1 as well: permutation cycles in '
                    'X-space are not the same as edge-subset simple cycles'),
    }
    with open(OUT, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', OUT, flush=True)


if __name__ == '__main__':
    main()
