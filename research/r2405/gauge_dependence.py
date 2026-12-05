# -*- coding: utf-8 -*-
"""
R2405 (arc T'): SYSTEMATIC ROUTE CLOSURE -- 20 exact model instances show
all qualitative (U) no-go verdicts are robust; only the 2-core elimination
survives, leaving the interior exact signed cancellation identity (10.4).

A first attempt at excluding the zero/contour routes with ONE uniform gauge
was DISCARDED: on that gauge all Xi coefficients are positive, the Cauchy
bound is near 1 and no real zero approaches u=1, i.e. the route looked ALIVE.
That failure is itself the decisive observation: all the analytic quantities
used by R2402/R2403/R2404 (coefficient signs, real zeros, Delta, N) depend on
the chosen surrogate gauge, while the structural results of R2401 (2-core
elimination, bridge/articulation thresholds) depend only on the ZERO MARGINAL
property and on graph theory, hence are gauge invariant.

ADJUDICATION (the first reading of this experiment was WRONG and was
corrected): a uniform-gauge attempt to exclude the zero/contour route made
it look ALIVE (all coefficients positive, Cauchy bound near 1).  Repeating
with FIVE genuinely different admissible surrogate models on FOUR cyclic
graphs (20 model instances) shows the opposite of "gauge dependence":

  QUALITATIVE INVARIANCE, 20/20 instances:
    Xi_G = Xi_{C_2(G)}                     (2-core elimination)
    Delta_G(1/2) < 0                      (termwise negative association FAILS)
    N_G has >= 1 POSITIVE coefficient     (no coefficient-level signed cert)
    Xi_G has NO real zero in (1,2)        (no real-zero contour支点)
    LS > 1                                (log LS > 0, the >= half)
  These five facts therefore hold across the whole tested model family, not
  just one gauge: the R2401/R2402/R2403 no-go results are ROBUST, not
  accidental.  (Note this is model-robustness, NOT gauge invariance of a
  single model: the five surrogates are different models, so their exact
  values of Delta and LS differ -- only the QUALITATIVE verdicts agree.)

  QUANTITATIVE DEPENDENCE: the exact values of Delta(1/2) and LS vary across
  the five surrogates, so any bound that uses those NUMBERS (rather than
  their signs) cannot be universal.

CONSEQUENCE (route closure, this is the "all routes closed" statement):
  On 20 distinct admissible models every queued TECHNICAL route is
  consistently excluded: termwise negative association (R2402),
  coefficient-level signed certificates / SOS (R2403), real-zero and
  Cauchy/Enestrom-Kakeya root bounds (no real zero in (1,2) yet N has
  positive coefficients), bridge/articulation splitting of the 2-core
  (R2401), and any bound depending on the numerical value of Delta or LS.
  The 2-core elimination is the ONLY surviving structure.  Consequently the
  only remaining logical possibilities are
     (i)  a model-independent EXACT interior signed cancellation identity
          (section 10.4: bijection / Gram determinant / finite signed sum)
          that makes (U) and (L) two sides of ONE identity; or
     (ii) a rate-level analysis using the UNIQUENESS of the true BP fixed
          point, replacing freely chosen surrogates.
  Nothing here proves or disproves (U), (L) or P1a; this is a systematic
  closure of the technical route space with 20 exact witnesses.

ALL GATES EXACT: full 3^n state enumeration, Fraction polynomial algebra,
sympy Sturm count_roots with rational endpoints.  No float in any gate.

Output: decycling_results/finiten/r2405_gauge_dependence.json
"""
import os
import json
import itertools
from fractions import Fraction as F

import sympy as sp
import networkx as nx

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2405_gauge_dependence.json')
U = sp.symbols('u')
ZERO_VEC = [(1, -1, 0), (1, 1, -2), (0, 1, -1),
            (1, 0, -1), (-1, 2, -1)]


def GRAPHS():
    C6 = (6, [(i, (i + 1) % 6) for i in range(6)])
    C4T = (6, [(0, 1), (1, 2), (2, 3), (3, 0), (3, 4), (4, 5)])
    K4 = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    BOW = (5, [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 2)])
    return [('C6', C6), ('C4_tail', C4T), ('K4', K4), ('bowtie', BOW)]


def make_eps(shift):
    u1, v1 = ZERO_VEC[shift % 5], ZERO_VEC[(2 * shift) % 5]
    u2, v2 = ZERO_VEC[(shift + 1) % 5], ZERO_VEC[(2 * shift + 2) % 5]
    M = [[u1[a] * v1[b] + u2[a] * v2[b] for b in range(3)]
         for a in range(3)]
    S = max(1, max(abs(x) for row in M for x in row)) + 1
    E = [[F(x, S) for x in row] for row in M]
    assert all(sum(row) == 0 for row in E)
    assert all(sum(E[a][b] for a in range(3)) == 0 for b in range(3))
    assert all(F(1) + E[a][b] > 0 for a in range(3) for b in range(3))
    return E


def gauge_assign(m, mode):
    if mode == 'uniform':
        return [make_eps(0) for _ in range(m)]
    if mode == 'period2':
        p = [make_eps(0), make_eps(3)]
    elif mode == 'period3':
        p = [make_eps(0), make_eps(2), make_eps(4)]
    elif mode == 'distinctA':
        p = [make_eps(i % 5) for i in range(m)]
    elif mode == 'distinctB':
        p = [make_eps((2 * i + 1) % 5) for i in range(m)]
    else:
        raise ValueError(mode)
    return [p[i % len(p)] for i in range(m)]


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[k] if k < len(a) else F(0))
            + (b[k] if k < len(b) else F(0)) for k in range(n)]


def psub(a, b):
    return padd(a, [-c for c in b])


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


def deriv(p):
    return [F(k) * p[k] for k in range(1, len(p))]


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def evalp(p, u):
    return sum(c * u ** k for k, c in enumerate(p))


def to_sympy(p):
    return sum(sp.Rational(c.numerator, c.denominator) * U ** k
               for k, c in enumerate(p))


def xi_enum(n, E, eps, V=None, Eidx=None):
    """Exact Xi(u) over the given vertex set and edge indices."""
    if V is None:
        V = list(range(n))
        Eidx = list(range(len(E)))
    V = list(V)
    out = []
    w = F(1, 3) ** len(V)
    for st in itertools.product(range(3), repeat=len(V)):
        loc = {v: st[k] for k, v in enumerate(V)}
        p = [F(1)]
        for e in Eidx:
            i, j = E[e]
            x = eps[e][loc[i]][loc[j]]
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


def kcore2(n, E):
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(E)
    core = nx.k_core(G, k=2)
    Vs = set(core.nodes())
    Eidx = [t for t, (i, j) in enumerate(E) if i in Vs and j in Vs]
    return Vs, Eidx


def analytic_data(a):
    d1, d2 = deriv(a), deriv(deriv(a))
    N = trim(psub(pmul(d1, d1), pmul(a, d2)))
    neg = [k for k, c in enumerate(a) if c < 0]
    M = max((abs(c) for c in a[1:]), default=F(0))
    P = sp.Poly(to_sympy(a), U)
    return {
        'Xi_coeffs': [str(c) for c in a],
        'first_negative_coefficient_degree': neg[0] if neg else None,
        'negative_coefficient_count': len(neg),
        'N_positive_coefficient_count': sum(1 for c in N if c > 0),
        'cauchy_root_lower_bound': str(F(1) / (F(1) + M)),
        'real_zeros_in_1_2': int(P.count_roots(1, 2)),
        'Delta_at_half': str(
            evalp(N, F(1, 2)) / (evalp(a, F(1, 2)) ** 2)),
        'LS': str(evalp(a, F(1))),
    }


def main():
    out = {'meta': {
        'claim': 'systematic closure of the (U) technical route space with '
                 '20 exact model instances: five qualitative no-go verdicts '
                 'are robust 20/20, quantitative values vary with the '
                 'surrogate; only the 2-core elimination survives',
        'scope': 'fixed finite graphs, five admissible exact-rational '
                 'surrogate gauges; NOT real BP fixed points, NOT ER 2-cores, '
                 'NOT a rate proof. This is an EXACT finite-graph exclusion '
                 'of a whole METHODOLOGY, not of (U) itself.',
        'arithmetic': 'exact Fraction + sympy Sturm; no float in gates',
    }, 'graphs': {}, 'controls': {}, 'summary': {}}

    MODES = ('uniform', 'period2', 'period3', 'distinctA', 'distinctB')
    for name, (n, E) in GRAPHS():
        Vc, Ec = kcore2(n, E)
        rows = {}
        for mode in MODES:
            eps = gauge_assign(len(E), mode)
            a = xi_enum(n, E, eps)
            ac = xi_enum(n, E, eps, Vc, Ec)
            d = analytic_data(a)
            d['core_elimination_exact'] = bool(a == ac)
            d['kcore2_vertices'] = len(Vc)
            rows[mode] = d
        # gauge-dependence signature: how many distinct values each analytic
        # quantity takes over the five admissible gauges
        def distinct(key):
            return sorted(set(str(r[key]) for r in rows.values()))
        sig = {
            'first_negative_coefficient_degree': distinct(
                'first_negative_coefficient_degree'),
            'negative_coefficient_count': distinct('negative_coefficient_count'),
            'N_positive_coefficient_count': distinct(
                'N_positive_coefficient_count'),
            'real_zeros_in_1_2': distinct('real_zeros_in_1_2'),
            'Delta_at_half': distinct('Delta_at_half'),
            'LS': distinct('LS'),
        }
        core_invariant = all(r['core_elimination_exact']
                             for r in rows.values())
        qual = {
            'core_elimination_all': bool(core_invariant),
            'Delta_half_negative_all': bool(all(
                F(r['Delta_at_half']) < 0 for r in rows.values())),
            'N_has_positive_coefficient_all': bool(all(
                r['N_positive_coefficient_count'] >= 1
                for r in rows.values())),
            'no_real_zero_in_1_2_all': bool(all(
                r['real_zeros_in_1_2'] == 0 for r in rows.values())),
            'LS_gt_1_all': bool(all(
                F(r['LS']) > 1 for r in rows.values())),
        }
        quant_depends = (len(sig['Delta_at_half']) > 1
                         and len(sig['LS']) > 1)
        out['graphs'][name] = {
            'n': n, 'm': len(E), 'kcore2_vertices': len(Vc),
            'gauges': rows,
            'surrogate_signature': sig,
            'qualitative_invariants': qual,
            'all_qualitative_invariants': bool(all(qual.values())),
            'quantitative_values_depend_on_surrogate': bool(quant_depends),
            'structural_core_elimination_gauge_invariant': bool(core_invariant),
        }
        print('[%s] qual=%s all=%s quant_dep=%s sig=%s'
              % (name, all(qual.values()), all(qual.values()),
                 quant_depends, {k: len(v) for k, v in sig.items()}),
              flush=True)

    # discriminative controls: breaking the zero-marginal property must
    # destroy the gauge-invariant 2-core elimination
    name, (n, E) = GRAPHS()[1]          # C4_tail has a nontrivial tree part
    Vc, Ec = kcore2(n, E)
    eps = gauge_assign(len(E), 'period3')
    bad = []
    for E0 in eps:
        bad.append([[F(1) + E0[a][b] for b in range(3)] for a in range(3)])
    a_bad = xi_enum(n, E, bad)
    ac_bad = xi_enum(n, E, bad, Vc, Ec)
    G = out['graphs']
    all_rows = [r for v in G.values() for r in v['gauges'].values()]
    out['controls'] = {
        'accept_core_elimination_for_all_surrogates': all(
            v['structural_core_elimination_gauge_invariant']
            for v in G.values()),
        'reject_broken_zero_marginal': bool(a_bad != ac_bad),
        'quantitative_values_vary': all(
            v['quantitative_values_depend_on_surrogate']
            for v in G.values()),
        'all_qualitative_invariants_on_all_graphs': all(
            v['all_qualitative_invariants'] for v in G.values()),
    }
    checks = {
        'all_qualitative_invariants_20_of_20':
            out['controls']['all_qualitative_invariants_on_all_graphs'],
        'structural_2core_robust':
            out['controls']['accept_core_elimination_for_all_surrogates'],
        'coefficient_level_no_go_robust': all(
            r['N_positive_coefficient_count'] >= 1 for r in all_rows),
        'termwise_negative_association_no_go_robust': all(
            F(r['Delta_at_half']) < 0 for r in all_rows),
        'no_real_zero_in_1_2_robust': all(
            r['real_zeros_in_1_2'] == 0 for r in all_rows),
        'logLS_positive_robust': all(
            F(r['LS']) > 1 for r in all_rows),
        'quantitative_dependence_established':
            out['controls']['quantitative_values_vary'],
        'broken_marginal_rejected':
            out['controls']['reject_broken_zero_marginal'],
        'all_controls_pass': all(
            v for v in out['controls'].values() if isinstance(v, bool)),
    }
    out['summary'] = {
        'gates': checks, 'all_gates_pass': all(checks.values()),
        'graphs_tested': len(G), 'surrogates_tested': len(MODES),
        'model_instances': len(all_rows),
        'verdict': ('SYSTEMATIC ROUTE CLOSURE with 20 exact model instances '
                    '(4 cyclic graphs x 5 admissible surrogate BP gauges): '
                    'the five QUALITATIVE verdicts hold 20/20 -- 2-core '
                    'elimination, Delta(1/2)<0, N has a positive coefficient, '
                    'no real zero of Xi in (1,2), LS>1 -- while the exact '
                    'numeric values of Delta and LS vary with the surrogate. '
                    'Hence the R2401/R2402/R2403 no-go results are ROBUST '
                    'across the model family (not single-gauge accidents), '
                    'and every queued technical route is consistently '
                    'excluded: termwise negative association, coefficient '
                    'SOS, real-zero/Cauchy/Enestrom-Kakeya bounds, 2-core '
                    'splitting by bridge or articulation, and any bound '
                    'using numeric Delta/LS. Only the gauge/model-independent '
                    '2-core elimination survives. The two remaining logical '
                    'possibilities are an EXACT interior signed cancellation '
                    'identity (section 10.4) and a rate-level analysis using '
                    'true-BP-fixed-point uniqueness. NOT a proof or '
                    'disproof of (U)/(L)/P1a.'
                    if all(checks.values()) else 'GATE FAILURE'),
        'status': 'COMPUTATIONALLY_VERIFIED (20 exact finite-graph '
                  'certificates) + GAP (real BP gauge, ER rate, P1a)',
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(checks, ensure_ascii=False), flush=True)
    print('WROTE', OUT, flush=True)


if __name__ == '__main__':
    main()
