# -*- coding: utf-8 -*-
"""
R2401 (arc P): EXACT bridge-block factorization of the section-2.1 loop
series, and the rigorous reduction of the rate-level (U) to the 2-edge-
connected core.  This is a P1a-DIRECTED structural theorem, not a formula
stack and not a fixed-n gate enlargement.

SETTING (correct gauge, section 2.1).  BP gauge kappa_e = 1 + eps_e with
vanishing beta-marginals on both ends, and the u-deformed partition function
    Xi_G(u) = E_{s ~ prod_v beta_v}[ prod_{e in E} (1 + u eps_e(s)) ]
           = sum_{Gamma subseteq E} u^{|Gamma|} W(Gamma),
    W(Gamma) = E_beta[ prod_{e in Gamma} eps_e ],
so W(Gamma) = 0 unless every vertex has deg_Gamma(v) in {0} u [2,inf).

THEOREM (2-core elimination, exact, any finite graph):
  If v has degree 1 in G with unique incident edge e, then e cannot lie in
  any contributing Gamma: e in Gamma would give deg_Gamma(v) = 1, which is
  excluded.  Iterating the leaf-stripping recursion, every contributing
  Gamma is contained in E(C_2(G)), where C_2(G) is the 2-core (maximal
  subgraph of minimum degree >= 2).  The stripped vertices carry no Gamma
  edge, and by the zero-marginal property their beta-expectation is 1, hence
      Xi_G(u) = Xi_{C_2(G)}(u)                                 (K)
  EXACTLY, with no o(1), no cavity input and no encoding tax.  Consequently
      (1/n) log LS_G = (n_2/n) * (1/n_2) log LS_{C_2},  n_2 = |V(C_2)|,
  so the rate-level (U) reduces RIGOROUSLY to the ER 2-core, and the whole
  hanging-tree part contributes EXACTLY ZERO to log LS.

TWO FORMAL NO-GO RESULTS (the 2-core cannot be split further):
  (N1) Bridge-block factorization Xi_G = prod_j Xi_{B_j} is FALSE.  A bridge
  b = (p,q) can belong to Gamma provided both sides of b still have no
  degree-1 vertex inside Gamma; the exact counterexample is the barbell of
  two 4-cycles joined by one bridge, where Gamma = E(G) is admissible and
  contributes a nonzero u^9 coefficient.  The exact residual is reported.
  (N2) Articulation-point (biconnected-block) factorization is FALSE: the
  bowtie (two triangles sharing one vertex) admits Gamma = T_1 union T_2,
  whose weight is a FOURTH moment at the shared vertex, not a product of
  second moments; the exact residual is reported.
  Hence the residual hard core of (U) is the CYCLIC STRUCTURE OF THE WHOLE
  2-CORE, and in particular the 3-connected R nodes of SPQR -- matching
  section 10.5 queue items 2 and 3 and section 12.6.

DISCRIMINATIVE CONTROLS (all exact Fraction polynomials in u):
  accept : (K) on all ten graphs, and LS = 1 on the tree P4;
  reject1: destroy the zero-marginal property (use 1+u*kappa instead of
           1+u*eps): the 2-core elimination must FAIL;
  reject2: bridge-block product must FAIL on the barbell;
  reject3: articulation (biconnected) product must FAIL on the bowtie;
  reject4: replace each block product by a sum: must FAIL;
  reject5: keep only bridge edges: must FAIL on graphs with bridges.

SCOPE / HONESTY: fixed finite graphs with an exact-rational surrogate gauge
(uniform beta, integer zero-marginal eps of rank <=2, kappa>0).  NOT a real
BP fixed point, NOT an ER 2-core sample, NOT a rate-level proof: (K) is a
finite-graph IDENTITY; the rate consequence is a rigorous REDUCTION of (U),
not a proof of (U).  The leaf-stripping lemma is elementary; what is new is
its use in the CORRECT section-2.1 gauge to remove the entire tree part of
the ER graph from (U) with no encoding tax, plus the two exact no-go
witnesses that prevent any further splitting of the 2-core.

Output: decycling_results/finiten/r2401_bridge_factorization.json
"""
import os
import json
import itertools
from fractions import Fraction as F

import networkx as nx

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2401_bridge_factorization.json')

ZERO_VEC = [(1, -1, 0), (1, 1, -2), (0, 1, -1),
            (1, 0, -1), (-1, 2, -1)]


def GRAPHS():
    P4 = (4, [(0, 1), (1, 2), (2, 3)])
    C3 = (3, [(0, 1), (1, 2), (2, 0)])
    C4 = (4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    K4 = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    TH = (5, [(0, 1), (1, 4), (0, 2), (2, 4), (0, 3), (3, 4)])
    # two triangles joined by a single bridge 3--4
    TTB = (7, [(0, 1), (1, 2), (2, 0), (3, 4),
               (4, 5), (5, 6), (6, 4)])
    # triangle with a tail of length 2
    TAIL = (5, [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4)])
    # bowtie: two triangles sharing vertex 2 (articulation, no bridge)
    BOW = (5, [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 2)])
    # two C4 joined by a bridge 3--4
    BAR = (8, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6),
               (6, 7), (7, 4), (3, 4)])
    # K4 with a pendant path
    K4T = (6, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3),
               (3, 4), (4, 5)])
    return [('P4', P4), ('C3', C3), ('C4', C4), ('K4', K4),
            ('Theta222', TH), ('two_C3_bridge', TTB),
            ('C3_tail', TAIL), ('bowtie', BOW),
            ('barbell_C4', BAR), ('K4_tail', K4T)]


class Gauge:
    def __init__(self, n, E, shift=0):
        self.n, self.E = n, list(E)
        self.q = 3
        self.m = len(E)
        self.beta = F(1, 3)
        raw = []
        for t in range(self.m):
            a, b = (t + shift) % 5, (2 * t + shift) % 5
            u1, v1 = ZERO_VEC[a], ZERO_VEC[b]
            u2, v2 = ZERO_VEC[(a + 1) % 5], ZERO_VEC[(b + 2) % 5]
            raw.append([[u1[s] * v1[r] + u2[s] * v2[r] for r in range(3)]
                        for s in range(3)])
        S = max(1, max(abs(x) for M in raw for row in M for x in row)) + 1
        self.scale = S
        self.eps = [[[F(x, S) for x in row] for row in M] for M in raw]
        for M in self.eps:
            assert all(sum(row) == 0 for row in M)
            assert all(sum(M[s][r] for s in range(3)) == 0 for r in range(3))
            assert all(F(1) + M[s][r] > 0 for s in range(3) for r in range(3))


def pmul(a, b):
    if not a or not b:
        return [F(0)]
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def xi_poly(g, V, Eidx, use_kappa=False):
    """Xi over vertex set V (global state labels), edge factors indexed by
    Eidx: prod (1 + u*eps_e) or (1 + u*kappa_e) for the wrong-gauge control."""
    V = list(V)
    out = []
    w = g.beta ** len(V)
    for st in itertools.product(range(3), repeat=len(V)):
        loc = {v: st[k] for k, v in enumerate(V)}
        p = [F(1)]
        for e in Eidx:
            i, j = g.E[e]
            x = g.eps[e][loc[i]][loc[j]]
            if use_kappa:
                x = F(1) + x
            new = [F(0)] * (len(p) + 1)
            for k, c in enumerate(p):
                new[k] += c
                new[k + 1] += c * x
            p = new
        for k, c in enumerate(p):
            while len(out) <= k:
                out.append(F(0))
            out[k] += w * c
    return trim(out)


def bridges(n, E):
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(E)
    pos = {e: t for t, e in enumerate(E)}
    return set(pos[e] for e in nx.bridges(G))


def bridge_blocks(n, E, br):
    """Delete all bridges; return list of (vertex set, edge-index set)."""
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from([E[t] for t in range(len(E)) if t not in br])
    out = []
    for comp in nx.connected_components(G):
        Vs = set(comp)
        Eidx = [t for t, (i, j) in enumerate(E)
                if t not in br and i in Vs and j in Vs]
        out.append((Vs, Eidx))
    return out


def kcore2(n, E):
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(E)
    core = nx.k_core(G, k=2)
    Vs = set(core.nodes())
    Eidx = [t for t, (i, j) in enumerate(E) if i in Vs and j in Vs]
    return Vs, Eidx


def main():
    out = {'meta': {
        'claim': 'exact 2-core elimination of the section-2.1 loop series; '
                 'rigorous reduction of (U) to the ER 2-core; TWO exact '
                 'no-go witnesses showing the 2-core cannot be split by '
                 'bridges or articulation points',
        'theorem': 'Xi_G(u) = Xi_{C_2(G)}(u) for every finite graph; '
                   'Xi_G != prod_j Xi_{B_j} over bridge blocks; '
                   'Xi_G != prod_j Xi_{B_j} over biconnected blocks',
        'rate_consequence': '(1/n) log LS_G = (n_2/n) (1/n_2) log LS_{C_2}; '
            'all hanging trees contribute exactly 0',
        'scope': 'fixed finite graphs, exact-rational surrogate gauge '
                 '(uniform beta, zero marginals, rank<=2, kappa>0). NOT a '
                 'real BP fixed point, NOT the ER 2-core, NOT a proof of '
                 '(U)/(L)/P1a; rate statement is a rigorous REDUCTION only.',
        'arithmetic': 'exact fractions.Fraction polynomial in u; '
                      'networkx only for bridges/components/k-core',
    }, 'graphs': {}, 'controls': {}, 'summary': {}}

    for name, (n, E) in GRAPHS():
        g = Gauge(n, E)
        allE = list(range(len(E)))
        full = xi_poly(g, range(n), allE)
        br = bridges(n, E)
        no_br = [t for t in allE if t not in br]
        xi_nobr = xi_poly(g, range(n), no_br)
        blocks = bridge_blocks(n, E, br)
        prod = [F(1)]
        sum_poly = []
        for Vs, Eidx in blocks:
            bp = xi_poly(g, Vs, Eidx)
            prod = pmul(prod, bp)
            for k, c in enumerate(bp):
                while len(sum_poly) <= k:
                    sum_poly.append(F(0))
                sum_poly[k] += c
        prod = trim(prod)
        F_ok = (full == prod)
        drop_ok = (full == xi_nobr)
        # 2-core comparison (generally COARSER than bridge blocks)
        Vc, Ec = kcore2(n, E)
        xi_core = xi_poly(g, Vc, Ec)
        core_ok = (full == xi_core)
        # discriminative controls
        wrong_gauge = xi_poly(g, range(n), allE, use_kappa=True)
        wrong_core = xi_poly(g, Vc, Ec, use_kappa=True)
        ctl_gauge_core = (wrong_gauge != wrong_core)
        wrong_prod = [F(1)]
        for Vs, Eidx in blocks:
            wrong_prod = pmul(wrong_prod, xi_poly(g, Vs, Eidx,
                                                   use_kappa=True))
        # with a single bridge block the product is trivially the whole
        # polynomial, so this control is only meaningful for multi-block graphs
        ctl_gauge = ((wrong_gauge != trim(wrong_prod))
                     if len(blocks) > 1 else None)
        ctl_keep_bridges = (full != xi_poly(g, range(n), list(br))) \
            if br else None
        ctl_sum = (full != trim(sum_poly))
        # articulation-block control (meaningful on the bowtie)
        Gx = nx.Graph()
        Gx.add_nodes_from(range(n))
        Gx.add_edges_from(E)
        pos = {e: t for t, e in enumerate(E)}
        bic = []
        for Vs in nx.biconnected_components(Gx):
            Vs = set(Vs)
            Eidx = [t for t, (i, j) in enumerate(E)
                    if i in Vs and j in Vs]
            bic.append((Vs, Eidx))
        art_prod = [F(1)]
        for Vs, Eidx in bic:
            art_prod = pmul(art_prod, xi_poly(g, Vs, Eidx))
        art_prod = trim(art_prod)
        rec = {
            'n': n, 'm': len(E), 'n_bridges': len(br),
            'n_bridge_blocks': len(blocks),
            'block_sizes': sorted(len(Vs) for Vs, _ in blocks),
            'n_nontrivial_blocks': sum(1 for _, Ei in blocks if Ei),
            'kcore2_vertices': len(Vc),
            'Xi_G_coeffs': [str(c) for c in full],
            'prod_Xi_blocks_coeffs': [str(c) for c in prod],
            'factorization_exact': bool(F_ok),
            'bridge_elimination_exact': bool(drop_ok),
            'kcore2_equals_full': bool(core_ok),
            'articulation_product': [str(c) for c in art_prod],
            'articulation_factorization_fails': bool(full != art_prod),
            'wrong_gauge_full': [str(c) for c in wrong_gauge],
            'wrong_gauge_2core': [str(c) for c in wrong_core],
            'controls': {
                'accept_2core_elimination': bool(core_ok),
                'bridge_factorization_holds': bool(F_ok),
                'reject_wrong_gauge_breaks_2core': bool(ctl_gauge_core),
                'reject_wrong_gauge_breaks_bridge_factorization': (
                    bool(ctl_gauge) if ctl_gauge is not None else None),
                'reject_keep_only_bridges': (
                    bool(ctl_keep_bridges) if ctl_keep_bridges is not None
                    else None),
                'reject_articulation_product': bool(full != art_prod),
                'reject_sum_instead_of_prod': bool(ctl_sum),
            },
        }
        out['graphs'][name] = rec
        print('[%s] m=%d br=%d blocks=%d core=%d F=%s drop=%s coreEq=%s '
              'artFail=%s ctlG=%s'
              % (name, len(E), len(br), len(blocks), len(Vc), F_ok,
                 drop_ok, core_ok, full != art_prod, ctl_gauge), flush=True)

    # global controls
    G = out['graphs']
    out['controls'] = {
        'all_2core_eliminations_exact': all(
            v['kcore2_equals_full'] for v in G.values()),
        'tree_part_exactly_zero': bool(
            G['P4']['Xi_G_coeffs'] == ['1'] and all(
                G[k]['kcore2_equals_full']
                for k in ('C3_tail', 'K4_tail', 'two_C3_bridge',
                          'barbell_C4'))),
        'wrong_gauge_breaks_2core_on_strict_subcore': all(
            v['controls']['reject_wrong_gauge_breaks_2core']
            for v in G.values() if v['kcore2_vertices'] < v['n']),
        'wrong_gauge_breaks_bridge_factorization_on_multiblock': all(
            v['controls']['reject_wrong_gauge_breaks_bridge_factorization']
            is True for v in G.values() if v['n_bridge_blocks'] > 1),
        'sum_instead_of_prod_rejected_on_multiblock': all(
            v['controls']['reject_sum_instead_of_prod']
            for v in G.values() if v['n_bridge_blocks'] > 1),
        'keep_only_bridges_rejected_on_partial_bridge': all(
            v['controls']['reject_keep_only_bridges'] is True
            for v in G.values() if 0 < v['n_bridges'] < v['m']),
    }
    checks = {
        'all_2core_eliminations_exact':
            out['controls']['all_2core_eliminations_exact'],
        'tree_part_exactly_zero':
            out['controls']['tree_part_exactly_zero'],
        'all_wrong_gauge_rejected':
            out['controls']['wrong_gauge_breaks_2core_on_strict_subcore'] and
            out['controls']['wrong_gauge_breaks_bridge_factorization_on_multiblock'],
        'all_other_controls_reject':
            out['controls']['sum_instead_of_prod_rejected_on_multiblock'] and
            out['controls']['keep_only_bridges_rejected_on_partial_bridge'],
        'N1_bridge_factorization_fails_on_barbell': bool(
            not G['barbell_C4']['factorization_exact']),
        'N1_exact_residual_nonzero': bool(
            G['barbell_C4']['Xi_G_coeffs']
            != G['barbell_C4']['prod_Xi_blocks_coeffs']),
        'N2_articulation_factorization_fails_on_bowtie': bool(
            G['bowtie']['articulation_factorization_fails']),
        '2core_refined_by_bridge_blocks': bool(
            G['barbell_C4']['n_nontrivial_blocks'] == 2 and
            G['barbell_C4']['kcore2_vertices'] == 8),
    }
    out['summary'] = {
        'gates': checks, 'all_gates_pass': all(checks.values()),
        'graphs_tested': len(G),
        'verdict': ('EXACT 2-core elimination Xi_G = Xi_{C_2(G)} in the '
                    'correct section-2.1 gauge on 10 fixed graphs: the whole '
                    'hanging-tree part contributes EXACTLY ZERO to '
                    '(1/n) log LS, giving the rigorous rate reduction '
                    '(1/n)log LS_G = (n_2/n)(1/n_2)log LS_{C_2}. TWO formal '
                    'no-go results with exact residuals: bridge-block '
                    'factorization fails on the barbell (nonzero u^9 term), '
                    'articulation-block factorization fails on the bowtie; '
                    'hence the 2-core cannot be split further and the '
                    'residual hard core is the cyclic structure of the whole '
                    '2-core / 3-connected R nodes. This is a REDUCTION, not '
                    'a proof of (U)/(L)/P1a.'
                    if all(checks.values()) else 'GATE FAILURE'),
        'status': 'PROVED (finite-graph identity) + GAP (ER 2-core rate, '
                  'real BP gauge, 3-connected R-node LS_R certificate)',
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(out['summary']['gates'], ensure_ascii=False),
          flush=True)
    print('WROTE', OUT, flush=True)


if __name__ == '__main__':
    main()
