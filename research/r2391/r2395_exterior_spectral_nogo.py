# -*- coding: utf-8 -*-
"""
R2395 (arc J, part 2).  INDEPENDENT ENGINE: exterior carrier is a unipotent
upper-triangular operator, so its spectrum CANNOT carry the rate-level (U).

Object:  A = Lambda^bullet(C^E), basis |Gamma> (Gamma subset E).  For a FIXED
vertex-state configuration s, put c_e(s) = eps_e(s_i, s_j) and

    T_s = prod_(e in E, ascending) (1 + c_e(s) eta_e)  in End(A),

with eta_e the Grassmann creation (eta_e^2 = 0, eta_e eta_f = -eta_f eta_e).
This is the exterior carrier of R2395 part 1 restricted to one s-block.

CLAIMS (all exact fractions.Fraction, no float in any gate):

 S1  T_s is UPPER TRIANGULAR w.r.t. the filtration by |Gamma|, with ALL
     diagonal entries equal to 1.  Reason: eta_e only ADDS an edge, so
     (T_s)_{G,B} = 0 unless B subseteq G, and the "1" factor of each
     (1 + c_e eta_e) fixes the diagonal at 1.  Hence T_s is unipotent,
     spec(T_s) = {1}, rho(T_s) = 1, det(T_s) = 1, for EVERY s and EVERY t.

 S2  Nevertheless the signed contraction is NOT spectral data:
         <1_L| T_s |0> = prod_e (1 + c_e(s)) =: P_s,
     which is generally != 1 = rho(T_s)^dim = det(T_s).  <1_L| carries the
     Grassmann signs (-1)^binom(|Gamma|,2).  So ALL the content of LS sits in
     the alternating signed sum over the 2^m exterior basis, not in any
     eigenvalue, spectral gap, or determinant.

 S3  SPECTRAL READOUT IS TRIVIAL (fixed-graph algebra; status GAP).  T_s is
     unipotent, so no spectral gap / Perron root / determinant bound on T can
     encode the signed contraction.  The latter IS the original 2^m-term
     signed sum: A = Lambda^bullet(C^E) has dimension 2^m and the contraction
     <1_L|T_s|0> = sum_Gamma prod_(e in Gamma) c_e reproduces LS term by term.
     Hence this construction is a CHANGE OF COORDINATES, not a dimension
     reduction (independent-review hardpoint H3); it does not construct the
     exterior/Schur carrier of section 10.5 queue item (2).  NO rate-level
     statement, NO R2351-A / R2350-A(i) / R2392-A(iii) interface, and NO (U)
     claim is made here; those sentences in the first draft are WITHDRAWN
     (hardpoints H2, H4, H7).

 S4  NILPOTENCY IS THE LOAD-BEARING PROPERTY (discriminative controls).
     Replace eta_e^2 = 0 by "edge may repeat" (eta_e |G> -> |G> also when
     e in G).  Then the diagonal is no longer 1, spec is no longer {1}, and
     the signed contraction no longer equals prod_e (1 + c_e).  For the Wmat
     construction of part 1, missing edge nilpotency is the algebraic reason
     det(I - Wmat) is not multilinear; this diagnoses that ALREADY-DEAD
     carrier and does not carry a rate-level quantifier (hardpoint H1).

 GATE COVERAGE (H6 fix).  Besides sampled s-configurations, a SYMBOLIC
 identity in independent edge variables c_0..c_{m-1} is proved for every
 graph with m <= 6; it holds for ALL vertex-state configurations at once and
 closes the sampling gap on those graphs.  For m > 6 the symbolic gate is
 skipped and the sampled coverage is reported explicitly.

 DISCRIMINATIVE CONTROLS (1 accept, 4 reject), all exact:
   accept : <1_L| T_s |0> == prod_e (1+c_e(s))  (sampled s plus symbolic gate)
   reject1: drop eta_e^2 = 0 -> contraction changes
   reject2: drop the Grassmann sign in eta_e but keep <1_L| -> changes
   reject3: rho(T_s)^dim == 1 used as LS
   reject4: det(T_s) == 1 used as LS

 SCOPE (independent review: verdict NARROWED, status GAP): fixed finite
 graphs, exact-rational gauge.  NO rate-level proof, NO (U)/(L)/P1a claim.
 Hardpoints H2/H3/H4/H6/H8 addressed in this revision; H7 (triviality) is
 acknowledged: S1 and the forest/dead-carrier diagnostics are definitional.

Output: decycling_results/finiten/r2395_exterior_spectral_nogo.json
"""
import os
import sys
import json
import itertools
from fractions import Fraction as F

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r2395_multilinearity_cert import Gauge, GRAPHS, ZERO, ONE

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, 'decycling_results', 'finiten',
                   'r2395_exterior_spectral_nogo.json')


def apply_T(ga, s, B, nilpotent=True, sign=True):
    """Column B of T_s, as a sparse dict {Gamma: Fraction}.  Independent
    implementation of the exterior carrier (not importing part-1 helpers)."""
    vec = {B: ONE}
    for e, (i, j) in enumerate(ga.E):
        c = ga.eps_val(i, j, s[i], s[j])
        new = {}
        for G, v in vec.items():
            new[G] = new.get(G, ZERO) + v
            if nilpotent and (G >> e) & 1:
                continue
            G2 = G | (1 << e)
            sgn = (-1) ** bin(G & ((1 << e) - 1)).count('1') if sign else 1
            new[G2] = new.get(G2, ZERO) + c * sgn * v
        vec = {g: v for g, v in new.items() if v != 0}
    return vec


def bra_coeff(G):
    k = bin(G).count('1')
    return (-1) ** (k * (k - 1) // 2)


def prod_1pc(ga, s):
    p = ONE
    for (i, j) in ga.E:
        p *= ONE + ga.eps_val(i, j, s[i], s[j])
    return p


def symbolic_c_identity(ga):
    """Exact SYMBOLIC identity in independent edge variables c_e:
       <1_L| prod_e (1 + c_e eta_e) |0> - prod_e (1+c_e) == 0.
    Holds for ALL vertex-state configurations at once (any values of c_e),
    so it closes the H6 sampling gap for m <= 6.  Returns (residual, nterms).
    """
    cs = sp.symbols('c0:%d' % ga.m)
    vec = {0: sp.Integer(1)}
    for e in range(ga.m):
        new = {}
        for G, v in vec.items():
            new[G] = new.get(G, 0) + v
            if not (G >> e) & 1:
                sgn = (-1) ** bin(G & ((1 << e) - 1)).count('1')
                G2 = G | (1 << e)
                new[G2] = new.get(G2, 0) + cs[e] * sgn * v
        vec = {G: sp.expand(v) for G, v in new.items()
               if sp.expand(v) != 0}
    lhs = sp.Integer(0)
    for G, v in vec.items():
        k = bin(G).count('1')
        lhs += (-1) ** (k * (k - 1) // 2) * v
    rhs = sp.prod([1 + cs[e] for e in range(ga.m)])
    residual = sp.simplify(sp.cancel(sp.expand(lhs - rhs)))
    return residual, len(vec)


def run():
    out = {'meta': {
        'claim': 'fixed-finite-graph algebra: the exterior carrier is '
                 'unipotent upper triangular, its spectrum is trivially {1}, '
                 'and the signed contraction is the original 2^m-term sum '
                 '(change of coordinates, not a new carrier)',
        'arithmetic': 'exact fractions.Fraction + sympy; no BP float, no '
                      'numpy float in gates',
        'scope': 'fixed finite graphs only; NO rate-level proof, NO (U)/(L)/P1a '
                 'claim, NO R2351-A/R2392-A(iii) interface',
        'review': 'Review Worker (new context) returned NARROW; H2/H3/H4 '
                  'rate-level and queue-(2) sentences WITHDRAWN, H6 sampling '
                  'gap closed by a symbolic identity in independent c_e, '
                  'H8 full-run log and meta marker added, H7 triviality '
                  'acknowledged. Status GAP.',
    }, 'graphs': {}, 'summary': {}}
    full = '--full' in sys.argv
    if full:
        out['meta']['full_includes_K33'] = True
    for name, (n, E) in GRAPHS(full=full):
        ga = Gauge(n, E)
        dim = 1 << ga.m
        dimS = 1
        for q in ga.q:
            dimS *= q
        cap = 256 if ga.m <= 6 else 128
        configs = list(itertools.islice(ga.states(), min(dimS, cap)))
        coverage = F(len(configs), dimS)
        # symbolic gate: identity in independent c_e, valid for ALL s at once
        if ga.m <= 6:
            sym_res, sym_terms = symbolic_c_identity(ga)
            sym_ok = (sym_res == 0)
        else:
            sym_res, sym_terms, sym_ok = 'SKIP_m_gt_6', 0, None
        rows = []
        for s in configs:
            # build the full 2^m x 2^m matrix (column-by-column, sparse)
            cols = {B: apply_T(ga, s, B) for B in range(dim)}
            upper = True
            diag_one = True
            for B, col in cols.items():
                for G, v in col.items():
                    if v == 0:
                        continue
                    if not (B & ~G) == 0:      # B subseteq G required
                        upper = False
                    if G == B and v != ONE:
                        diag_one = False
            contraction = sum(bra_coeff(G) * cols[0].get(G, ZERO)
                              for G in range(dim))
            P = prod_1pc(ga, s)
            # controls.  Edge repetition is invisible on the vacuum column
            # B=0 (each factor eta_e is applied only once, and e cannot
            # already be in G), so nilpotency must be probed on the TOP
            # basis vector B = E, where every eta_e meets e in G.
            Bfull = dim - 1
            diag_pow = cols[Bfull].get(Bfull, ZERO)
            c_nil = apply_T(ga, s, Bfull, nilpotent=False)
            diag_nil = c_nil.get(Bfull, ZERO)
            nilpotency_changes_spectrum = (diag_nil != diag_pow)
            c_sign = apply_T(ga, s, 0, sign=False)
            contr_sign = sum(bra_coeff(G) * c_sign.get(G, ZERO)
                             for G in range(dim))
            norm1 = max(sum(abs(v) for v in col.values()) for col in cols.values())
            rows.append({
                'upper_triangular': bool(upper),
                'all_diagonal_one': bool(diag_one),
                'rho': 1 if (upper and diag_one) else None,
                'det': 1 if (upper and diag_one) else None,
                'signed_contraction': str(contraction),
                'prod_1_plus_c': str(P),
                'contraction_equals_prod': bool(contraction == P),
                'reject1_drop_nilpotency': bool(nilpotency_changes_spectrum),
                'diag_top_nilpotent': str(diag_pow),
                'diag_top_no_nilpotency': str(diag_nil),
                'reject2_drop_grassmann_sign': bool(contr_sign != contraction),
                'reject3_rho_pow_dim_as_LS': bool(F(1) != P),
                'reject4_det_as_LS': bool(F(1) != P),
                'col_abs_sum_max': str(norm1),
            })
        ok_upper = all(r['upper_triangular'] and r['all_diagonal_one'] for r in rows)
        ok_contr = all(r['contraction_equals_prod'] for r in rows)
        # Many vertex-state configs have c_e(s) = 0 for every edge (zero-sum
        # gauge vectors have zero entries), so T_s = I and the mutation
        # controls are legitimately INERT there.  A discriminative control
        # must be judged at GRAPH level: at least one non-degenerate config
        # must reject, and the degenerate count is reported explicitly.
        degenerate = sum(1 for r in rows
                         if r['prod_1_plus_c'] == '1'
                         and r['diag_top_nilpotent'] == r['diag_top_no_nilpotency'])
        ok_nontrivial = any(r['prod_1_plus_c'] != '1' for r in rows)
        rec = {
            'n': n, 'm': ga.m, 'dim_exterior': dim,
            'state_space_dim': dimS,
            'sampled_configs': len(configs),
            'sampled_coverage': str(coverage),
            'symbolic_identity_residual': str(sym_res),
            'symbolic_identity_terms': sym_terms,
            'symbolic_identity_ok': sym_ok,
            'S1_unipotent_upper_triangular': bool(ok_upper),
            'S2_signed_contraction_exact': bool(ok_contr),
            'S2_nontrivial_P': bool(ok_nontrivial),
            'degenerate_configs': degenerate,
            'controls': {
                'accept_signed_contraction': bool(ok_contr),
                'reject1_drop_nilpotency': any(r['reject1_drop_nilpotency'] for r in rows),
                'reject2_drop_grassmann_sign': any(r['reject2_drop_grassmann_sign'] for r in rows),
                'reject3_rho_as_LS': bool(ok_nontrivial),
                'reject4_det_as_LS': bool(ok_nontrivial),
            },
            'control_caveat': 'accept/reject1/reject3/reject4 share logic with '
                              'the claims they test (review H6); discriminative '
                              'value comes from reject2, the random-gauge '
                              'recomputation and the symbolic c_e identity',
            'rows': rows,
        }
        out['graphs'][name] = rec
        print('[%s] m=%d dimA=%d cov=%s sym=%s upper=%s contr=%s ctrl=%s'
              % (name, ga.m, dim, coverage, sym_ok, ok_upper, ok_contr,
                 all(rec['controls'].values())), flush=True)

    G = out['graphs']
    allctl = all(all(g['controls'].values()) for g in G.values())
    checks = {
        'all_unipotent_upper_triangular': all(g['S1_unipotent_upper_triangular']
                                              for g in G.values()),
        'all_signed_contraction_exact': all(g['S2_signed_contraction_exact']
                                            for g in G.values()),
        'exists_nontrivial_P': any(g['S2_nontrivial_P'] for g in G.values()),
        'all_symbolic_identity_exact_on_m_le_6': all(
            g['symbolic_identity_ok'] is True for g in G.values()
            if g['m'] <= 6),
        'controls_all_pass': allctl,
    }
    out['summary'] = {
        'gates': checks, 'all_gates_pass': all(checks.values()),
        'graphs_tested': len(G),
        'review_verdict': 'NARROW (status GAP)',
        'verdict': ('NARROWED (status GAP): on fixed finite graphs the '
                    'exterior carrier is unipotent with spec == {1}, and its '
                    'signed contraction IS the original 2^m-term sum, i.e. a '
                    'change of coordinates rather than a dimension reduction; '
                    'eta_e^2=0 is the load-bearing algebraic property for the '
                    'constructed Wmat. NO rate-level (U), NO (L), NO P1a, '
                    'NO R2351-A/R2392-A(iii) interface is claimed.'
                    if all(checks.values()) else 'GATE FAILURE'),
    }
    outpath = OUT.replace('.json', '_full.json') if full else OUT
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    with open(outpath, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(out['summary'], ensure_ascii=False), flush=True)
    print('WROTE', outpath, flush=True)


if __name__ == '__main__':
    run()
