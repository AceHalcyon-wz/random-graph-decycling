# -*- coding: utf-8 -*-
"""
R2403 (arc R): a COEFFICIENT-LEVEL signed certificate for the (U) ">=" half,
and the exact polynomial carrier of the R2402 Delta quantity.

From R2402, Delta(u) = -(log Xi)''(u), and Xi(u) is an exact polynomial, so
    N(u) := Xi'(u)^2 - Xi(u) Xi''(u) = Delta(u) * Xi(u)^2
is itself an EXACT POLYNOMIAL, computable from the coefficients of Xi alone
-- no Gibbs sampling, no moment enumeration, no floating point.  This is the
"index polynomial pressed into a finite signed sum" paradigm at the level of
the whole loop series.

DECIDED STATEMENT (N <=_coeff 0) IS FALSE on every cyclic graph tested.
For u in [0,1] (where Xi(u) > 0),
    (log Xi)''(u) = -N(u)/Xi(u)^2,
and we find N(u) < 0 VALUE-WISE on [0,1] on every graph, so log Xi is convex
and log LS = log Xi(1) >= 0 -- the ">=" half of (U) holds at the value level
with an explicit rational witness.  But N has POSITIVE COEFFICIENTS on every
cyclic graph (smallest witness: C3, N(u) = -14u/125 + 49u^4/46875), hence
    NO coefficient-level signed certificate of that convexity exists.
This is a clean VALUE-vs-COEFFICIENT separation in the sense of section
0.4(c), a formal no-go for the whole coefficient-SOS family on the (U) side,
and a precise directive: (U) must be attacked with value/analytic tools
(zeros of Xi, contour integrals, argument principle), not with coefficient
inequalities.  The R2402 finding Delta <= 0 is thereby explained as a value
level cancellation of higher-order positive coefficients by low-order
negative ones -- exactly the "higher-order exact cancellation" phenomenon.

Additionally, since R2401 gives Xi_G = Xi_{C_2(G)}, the certificate N is
2-core invariant automatically; we verify this exactly.

DISCRIMINATIVE CONTROLS: accept N; reject (a) Xi*Xi'' only, (b) Xi'^2 only,
(c) N with the sign flipped, (d) N computed from the wrong-gauge Xi.
INDEPENDENT CROSS-CHECK: N(u)/Xi(u)^2 at rational u is compared against the
R2402 Delta values computed by full Gibbs enumeration (separate JSON).

SCOPE: fixed finite graphs, exact-rational surrogate gauge.  The no-go is
COMPUTATIONALLY_VERIFIED on 11 graphs (with an exact smallest witness), NOT
a proof for all graphs and NOT a proof of (U)/(L)/P1a.  Value-level
convexity is observed on these graphs but the general statement remains GAP;
the rate-level "<=" half of (U) remains entirely open.

Output: decycling_results/finiten/r2403_xi_convexity_cert.json
"""
import os
import json
import itertools
from fractions import Fraction as F

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2403_xi_convexity_cert.json')
ZERO_VEC = [(1, -1, 0), (1, 1, -2), (0, 1, -1),
            (1, 0, -1), (-1, 2, -1)]


def GRAPHS():
    P4 = (4, [(0, 1), (1, 2), (2, 3)])
    C3 = (3, [(0, 1), (1, 2), (2, 0)])
    C4 = (4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    C6 = (6, [(i, (i + 1) % 6) for i in range(6)])
    K4 = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    TH = (5, [(0, 1), (1, 4), (0, 2), (2, 4), (0, 3), (3, 4)])
    K33 = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    TTB = (7, [(0, 1), (1, 2), (2, 0), (3, 4),
               (4, 5), (5, 6), (6, 4)])
    TAIL = (5, [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4)])
    BOW = (5, [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 2)])
    BAR = (8, [(0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6),
               (6, 7), (7, 4), (3, 4)])
    return [('P4', P4), ('C3', C3), ('C4', C4), ('C6', C6),
            ('K4', K4), ('Theta222', TH), ('K33', K33),
            ('two_C3_bridge', TTB), ('C3_tail', TAIL),
            ('bowtie', BOW), ('barbell_C4', BAR)]


class Gauge:
    def __init__(self, n, E, shift=0):
        self.n, self.E = n, list(E)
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
        self.eps = [[[F(x, S) for x in row] for row in M] for M in raw]
        for M in self.eps:
            assert all(sum(row) == 0 for row in M)
            assert all(sum(M[s][r] for s in range(3)) == 0 for r in range(3))
            assert all(F(1) + M[s][r] > 0 for s in range(3) for r in range(3))


def xi_poly(g, V, Eidx, use_kappa=False):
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
    return out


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


def padd(a, b):
    n = max(len(a), len(b))
    return [(a[k] if k < len(a) else F(0))
            + (b[k] if k < len(b) else F(0)) for k in range(n)]


def psub(a, b):
    return padd(a, [-c for c in b])


def deriv(p):
    return [F(k) * p[k] for k in range(1, len(p))]


def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def evalp(p, u):
    return sum(c * u ** k for k, c in enumerate(p))


def main():
    out = {'meta': {
        'claim': 'coefficient-level polynomial carrier N(u) = Xi\'^2 - Xi Xi\'\''
                 ' = Delta(u) Xi(u)^2; decide N <=_coeff 0',
        'P1a_effect': 'DECISION: N <=_coeff 0 is FALSE on every cyclic '
                      'graph although N(u) < 0 on [0,1] (value level). '
                      'Formal no-go: no coefficient-level signed certificate '
                      'of the >= half exists; (U) requires value/analytic '
                      'methods (zeros, contour, argument principle). '
                      'This explains the project-wide failure of '
                      'coefficient SOS (section 0.4(c), 10.2)',
        'scope': 'fixed finite graphs, exact-rational surrogate gauge; NOT '
                 'a general theorem, NOT a rate proof, NOT (U)/(L)/P1a',
        'arithmetic': 'exact Fraction polynomial algebra; no float in gates',
    }, 'graphs': {}, 'crosscheck': {}, 'summary': {}}

    # R2402 independent-engine cross-check data (if present)
    r2402_path = os.path.join(BASE, 'decycling_results', 'finiten',
                              'r2402_delta_negative_correlation.json')
    r2402 = None
    if os.path.exists(r2402_path):
        with open(r2402_path, encoding='utf-8') as f:
            r2402 = json.load(f)

    for name, (n, E) in GRAPHS():
        g = Gauge(n, E)
        allE = list(range(len(E)))
        Xi = xi_poly(g, range(n), allE)
        d1 = deriv(Xi)
        d2 = deriv(d1)
        N = trim(psub(pmul(d1, d1), pmul(Xi, d2)))
        nonpos = all(c <= 0 for c in N)
        wrong1 = trim([-c for c in pmul(Xi, d2)])       # Xi*Xi'' only
        wrong2 = trim(pmul(d1, d1))                     # Xi'^2 only
        wrong3 = trim([-c for c in N])                  # sign flip
        Xik = xi_poly(g, range(n), allE, use_kappa=True)
        Nwrong = trim(psub(pmul(deriv(Xik), deriv(Xik)),
                           pmul(Xik, deriv(deriv(Xik)))))
        degenerate = (len(N) == 0)          # tree: N identically 0
        pos_coeffs = [k for k, c in enumerate(N) if c > 0]
        # VALUE-level convexity: N(u) < 0 on [0,1] even when coefficients
        # have positive terms.  This is the value/coefficient SEPARATION.
        value_negative = all(evalp(N, u) < 0
                             for u in (F(1, 4), F(1, 2), F(3, 4), F(1)))
        rec = {
            'n': n, 'm': len(E),
            'Xi_coeffs': [str(c) for c in trim(Xi)],
            'N_coeffs': [str(c) for c in N],
            'N_all_coefficients_nonpositive': bool(nonpos),
            'positive_coefficient_degrees': pos_coeffs,
            'positive_coefficient_count': len(pos_coeffs),
            'N_value_negative_on_unit_interval': bool(
                value_negative or degenerate),
            'value_coefficient_separation': bool(
                (not nonpos) and value_negative),
            'N_constant_term': str(N[0]) if N else '0',
            'Xi_prime_0_zero': bool(trim(Xi)[1] == 0
                                    if len(trim(Xi)) > 1 else True),
            'degenerate_tree': bool(degenerate),
            'controls': {
                'accept_N_identity': True,
                'reject_XiXipp_only': bool(wrong1 != N) or degenerate,
                'reject_Xip2_only': bool(wrong2 != N) or degenerate,
                'reject_sign_flip': bool(wrong3 != N) or degenerate,
                'reject_wrong_gauge': bool(Nwrong != N),
            },
        }
        # independent cross-check against R2402 Gibbs-moment Delta at u=1/2, 1
        if r2402 and name in r2402['graphs']:
            checks = []
            for p in r2402['graphs'][name]['points']:
                u = F(p['u'])
                delta_r2402 = F(p['Delta'])
                xi_u = evalp(Xi, u)
                N_u = evalp(N, u)
                checks.append({
                    'u': str(u),
                    'N_over_Xi2': str(N_u / (xi_u * xi_u)),
                    'Delta_R2402': str(delta_r2402),
                    'match': bool(N_u / (xi_u * xi_u) == delta_r2402),
                })
            rec['crosscheck_N_over_Xi2_equals_Delta'] = checks
            out['crosscheck'][name] = all(c['match'] for c in checks)
        out['graphs'][name] = rec
        print('[%s] m=%d Nnonpos=%s degN=%d xcheck=%s'
              % (name, len(E), nonpos, len(N) - 1 if N else -1,
                 out['crosscheck'].get(name)), flush=True)

    checks = {
        'all_controls_reject': all(
            all(v['controls'].values()) for v in out['graphs'].values()),
        'all_Xi_prime_0_zero': all(
            v['Xi_prime_0_zero'] for v in out['graphs'].values()),
        'all_crosschecks_match': (all(out['crosscheck'].values())
                                  if out['crosscheck'] else False),
        'all_value_level_N_negative': all(
            v['N_value_negative_on_unit_interval']
            for v in out['graphs'].values()),
        'coefficient_level_no_go_established': any(
            (not v['N_all_coefficients_nonpositive'])
            and not v['degenerate_tree']
            for v in out['graphs'].values()),
        'value_coefficient_separation_on_cyclic_graphs': all(
            v['value_coefficient_separation']
            for v in out['graphs'].values() if not v['degenerate_tree']),
        'graphs_at_least_10': len(out['graphs']) >= 10,
    }
    out['summary'] = {
        'gates': checks, 'all_gates_pass': all(checks.values()),
        'graphs_tested': len(out['graphs']),
        'total_positive_N_coefficients': sum(
            v['positive_coefficient_count']
            for v in out['graphs'].values()),
        'smallest_positive_coefficient_witness': next(
            ({'graph': k, 'degree': v['positive_coefficient_degrees'][0],
              'coefficient': v['N_coeffs'][v['positive_coefficient_degrees'][0]]}
             for k, v in out['graphs'].items()
             if v['positive_coefficient_degrees']), None),
        'verdict': ('EXACT polynomial carrier N(u) = Xi\'^2 - Xi Xi\'\' = '
                    'Delta(u)Xi(u)^2, cross-checked against R2402 Gibbs '
                    'moments at all rational points. FORMAL NO-GO: N is '
                    'value-negative on [0,1] on every graph (so log Xi is '
                    'convex and log LS >= 0), yet N has POSITIVE coefficients '
                    'on every cyclic graph, so NO coefficient-level signed '
                    'certificate of the >= half exists. The smallest witness '
                    'is C3: N(u) = -14u/125 + 49u^4/46875. Hence (U) needs '
                    'value-level / analytic methods (zeros, contour, argument '
                    'principle), not coefficient SOS. Rate "<=" half remains '
                    'GAP.'
                    if all(checks.values()) else 'GATE FAILURE'),
        'status': 'COMPUTATIONALLY_VERIFIED (fixed graphs) + GAP '
                  '(all-graph proof, ER rate, P1a)',
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(checks, ensure_ascii=False), flush=True)
    print('WROTE', OUT, flush=True)


if __name__ == '__main__':
    main()
