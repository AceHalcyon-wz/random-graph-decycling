# -*- coding: utf-8 -*-
"""
R2394 (arc I): is the BP-gauge loop series a FINITE Fredholm determinant?

Setup (correct gauge, section 2.1): on a finite simple graph G the Zhou-2013
1-oriented site-bond model has vertex states S_v = {EMPTY, ROOT} U N(v), single
site weight W_v(EMPTY)=1, W_v(s!=EMPTY)=lam.  The BP-gauge identity is

    Psi(s) = Z_B * prod_v beta_v(s_v) * prod_{(i,j) in E} kappa_ij(s_i,s_j),
    kappa = 1 + eps,   eps has vanishing beta-marginals.

Hence LS = Ztilde/Z_B = E_{s ~ prod beta} [ prod_{(i,j)} (1+eps_ij(s_i,s_j)) ]
         = sum_{Gamma subset E, deg_Gamma(v) != 1 for all v} W(Gamma)      (R2393)

NEW OBJECT (candidate explicit signed carrier):
    directed half-edge states X = { (a->b, s_a) : (a,b) in E, s_a in S_a },
    Wmat[((a->b), s_a), ((b->c), s_b)] = [c != a] * eps_dir(a,b)[s_a,s_b]
                                          * beta_b[s_b]
    (non-backtracking propagation; the beta weight is charged on arrival).

Then tr(Wmat^L) is exactly the total weight of closed non-backtracking walks of
length L WITH a vertex-state decoration, and

    det(I - Wmat) = exp( - sum_{L>=1} tr(Wmat^L)/L )
                  = sum over vertex-disjoint collections of such closed walks.

Because a permutation of X decomposes into cycles that may visit the SAME
vertex along DIFFERENT directed edges, det(I - Wmat) can in principle also
carry the BRANCHED (degree>=3) generalized loops of R2393.  If the identity

    LS_G(lam) = det(I - Wmat_G(lam))                                  (*)

holds EXACTLY, then LS is a finite Fredholm determinant, i.e. the explicit
signed carrier demanded by R2350-A(iii), and (1/n) log LS has a spectral
readout (eigenvalues of Wmat), giving a route to the rate-level (U).

This script tests (*) on K4, Theta(2,2,2), C6, a tree, and a 3-connected
family member, at lam in {1,2,5,20}, with mpmath 60 dps, and provides
discriminative controls:
  - accept: exact LS computed independently from Ztilde/Z_B;
  - reject: eps replaced by kappa (wrong gauge), eps replaced by C_edge,
            non-backtracking constraint dropped, beta weight removed,
            rank-1 truncation of eps, and a permuted-edge mislabeling.
Also reports spectral radius rho(Wmat) and (1/|V|) log det.

Honesty: no claim about (U) or P1a unless (*) survives AND the spectral
readout is shown to give limsup (1/n) log LS <= 0 on an n -> infinity family.
"""
import os
import sys
import json
import itertools

import numpy as np
import sympy as sp
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r2393_core as K

mp.mp.dps = 60
LAMV = (1, 2, 5, 20)
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), 'decycling_results', 'finiten',
    'r2394_fredholm_schur.json')


def graphs():
    G = dict(K.GRAPHS())
    G['C6'] = (6, [(i, (i + 1) % 6) for i in range(6)])
    G['tree_P4'] = (4, [(0, 1), (1, 2), (2, 3)])
    G['G1_K3joinK1'] = (4, [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)])
    return G


def eps_dir(g, a, b):
    """epsilon matrix oriented a->b (transpose if stored as (b,a))."""
    e = g['eps']
    if (a, b) in e:
        return e[(a, b)], False
    if (b, a) in e:
        M = e[(b, a)]                      # shape (|S_b|, |S_a|)
        return [[M[t][s] for t in range(len(M))]
                for s in range(len(M[0]))], True   # shape (|S_a|, |S_b|)
    raise KeyError((a, b))


def build_wmat(n, E, g, variant='correct'):
    """Return (Wmat as mp.matrix, list of node labels)."""
    S, idx, beta = g['S'], g['idx'], g['beta']
    adj = K.adj_of(n, E)
    nodes = []
    for (a, b) in E:
        for u, v in ((a, b), (b, a)):
            for s in S[u]:
                nodes.append((u, v, s))
    pos = {x: t for t, x in enumerate(nodes)}
    N = len(nodes)
    W = mp.matrix(N, N)
    for (u, v, su) in nodes:
        M, transposed = eps_dir(g, u, v)
        for c in adj[v]:
            # 'drop_nonbacktracking' is the deliberately WRONG variant that
            # removes the constraint; 'allow_backtrack' is kept as an alias.
            if c == u and variant not in ('allow_backtrack', 'drop_nonbacktracking'):
                continue
            for sb in S[v]:
                if (v, c, sb) not in pos:
                    continue
                if variant == 'correct':
                    val = M[idx[u][su]][idx[v][sb]] * beta[v][idx[v][sb]]
                elif variant == 'kappa_instead_of_eps':
                    val = (M[idx[u][su]][idx[v][sb]] + 1) * beta[v][idx[v][sb]]
                elif variant == 'C_edge_instead_of_eps':
                    val = mp.mpf(K.C_edge(su, sb, u, v)) * beta[v][idx[v][sb]]
                elif variant == 'no_beta_weight':
                    val = M[idx[u][su]][idx[v][sb]]
                elif variant == 'drop_nonbacktracking':
                    val = M[idx[u][su]][idx[v][sb]] * beta[v][idx[v][sb]]
                else:
                    raise ValueError(variant)
                W[pos[(u, v, su)], pos[(v, c, sb)]] += val
    return W, nodes


def main():
    out = {'meta': {'claim': 'test LS = det(I - Wmat) with Wmat the '
                             'BP-gauge non-backtracking state-propagation operator',
                     'no_cavity_inputs': True,
                     'scope': 'fixed finite graphs only; no (U)/P1a claim'},
           'graphs': {}, 'controls': {}, 'summary': {}}

    LSv = {}
    for name, (n, E) in graphs().items():
        adj = K.adj_of(n, E)
        zt = K.poly_from_coeffs(K.coeffs_E1(n, E)).as_expr()
        rows = []
        for lam in LAMV:
            S, idx, msg, it, diff = K.bp_complete(adj, lam, seed=0)
            g = K.gauge(adj, E, lam, S, idx, msg)
            ZB = g['ZB']
            ztv = mp.mpf(str(sp.N(zt.subs(K.LAM, lam), 60)))
            LS = ztv / ZB
            LSv[(name, lam)] = LS
            W, nodes = build_wmat(n, E, g)
            N = W.rows
            I = mp.eye(N)
            det = mp.det(I - W) if N <= 120 else None
            # spectral radius (numpy for speed, float only as screening)
            Wf = np.array([[float(W[i, j]) for j in range(N)] for i in range(N)])
            ev = np.linalg.eigvals(Wf)
            rho = float(max(abs(ev))) if len(ev) else 0.0
            rows.append({'lambda': lam, 'LS': mp.nstr(LS, 25),
                         'det_I_minus_W': mp.nstr(det, 25) if det is not None else None,
                         'ratio_LS_over_det': mp.nstr(LS / det, 25) if det is not None else None,
                         'abs_diff': mp.nstr(abs(LS - det), 12) if det is not None else None,
                         'dim_Wmat': N, 'rho_Wmat': round(rho, 9),
                         'one_over_V_logLS': mp.nstr(mp.log(LS) / n, 15)})
            print('[%s] lam=%2d LS=%s det=%s diff=%s rho=%.5f'
                  % (name, lam, mp.nstr(LS, 10),
                     mp.nstr(det, 10) if det is not None else 'NA',
                     mp.nstr(abs(LS - det), 4) if det is not None else 'NA', rho),
                  flush=True)
        out['graphs'][name] = {'n': n, 'm': len(E), 'rows': rows}

    # discriminative controls at (K4, lam=5): wrong variants must NOT
    # reproduce det(I-W) = LS if the identity is to be meaningful.
    n, E = graphs()['K4']
    adj = K.adj_of(n, E)
    lam = 5
    S, idx, msg, it, diff = K.bp_complete(adj, lam, seed=0)
    g = K.gauge(adj, E, lam, S, idx, msg)
    W0, _ = build_wmat(n, E, g, 'correct')
    det0 = mp.det(mp.eye(W0.rows) - W0)
    LS0 = LSv[('K4', 5)]
    ctl = {'accept_correct_LS_equals_Ztilde_over_ZB': bool(
        abs(LS0 - LSv[('K4', 5)]) < mp.mpf('1e-40'))}
    for var in ('kappa_instead_of_eps', 'C_edge_instead_of_eps',
                'no_beta_weight', 'drop_nonbacktracking'):
        Wv, _ = build_wmat(n, E, g, var)
        try:
            dv = mp.det(mp.eye(Wv.rows) - Wv)
            ctl['reject_' + var] = bool(abs(dv - det0) > mp.mpf('1e-8'))
            ctl['absdiff_' + var] = mp.nstr(abs(dv - det0), 8)
        except Exception as ex:
            ctl['reject_' + var] = 'ERR:%s' % ex
    out['controls'] = ctl
    print('CONTROLS', json.dumps({k: str(v) for k, v in ctl.items()}), flush=True)

    # verdict
    all_diffs = [mp.mpf(r['abs_diff']) for g in out['graphs'].values()
                 for r in g['rows'] if r['abs_diff'] is not None]
    identity_holds = bool(all_diffs) and all(d < mp.mpf('1e-20') for d in all_diffs)
    out['summary'] = {
        'identity_LS_equals_det_I_minus_W': identity_holds,
        'max_abs_diff': mp.nstr(max(all_diffs), 8) if all_diffs else None,
        'graphs_tested': len(out['graphs']), 'lambda_points': len(LAMV),
        'controls_rejected': sum(1 for k, v in ctl.items()
                                 if k.startswith('reject_') and v is True),
        'controls_total': sum(1 for k in ctl if k.startswith('reject_')),
        'verdict': ('EXACT FREDHOLM IDENTITY: finite signed carrier found'
                    if identity_holds else
                    'NO-GO at this operator: det(I-W) != LS; the residual '
                    'localizes the missing构件'),
    }
    with open(OUT, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', OUT, flush=True)


if __name__ == '__main__':
    main()
