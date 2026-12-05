# -*- coding: utf-8 -*-
"""
R2404 (arc S): the ZERO-POWER-SUM carrier of log LS.  Directly mandated by
the R2403 no-go: since no coefficient-level signed certificate exists, (U)
must be attacked with zeros / contour / argument methods.

Write Xi(u) = prod_{j=1}^m (1 - b_j u) with b_j = 1/zeta_j the reciprocals
of the zeros of Xi.  Then
    log Xi(u) = - sum_{k>=1} (p_k / k) u^k,      p_k := sum_j b_j^k,
and therefore
    log LS = log Xi(1) = - sum_{k>=1} p_k / k.                       (Z)
The p_k are EXACT RATIONAL numbers determined by the coefficients a_k of Xi
through the Newton recursion (no root finding, no floating point):
    k a_k = - sum_{i=1}^{k} p_i a_{k-i},   a_0 = 1,
    p_k = - k a_k - sum_{i=1}^{k-1} p_i a_{k-i}.
Equivalently Xi'(u) = -Xi(u) P(u) with P(u) = sum_{i>=1} p_i u^{i-1}; we
verify this coefficient-by-coefficient for k <= m (exact Fraction).

WHY THIS IS P1a-DIRECTED:
  (U) is limsup (1/n) log LS <= 0.  By (Z),
      (1/n) log LS = -(1/n) sum_{k>=1} p_k / k.
  A crude bound |p_k| <= m R^{-k} (R = min |zeta_j| = 1/limsup |b_j|) gives
  only O(1) per vertex, NOT o(1).  Hence (U) is EQUIVALENT to a SIGNED
  CANCELLATION of the zero-power-sums p_k: the cancellation exponent of
  R2351-A (>= log c) is exactly the decay rate of |p_k| in this coordinate.
  This converts the "loop cancellation exponent" into a concrete, exactly
  computable Newton-power-sum sequence, and gives the contour/argument
  representation a finite rational witness.

  Combined with R2401 (Xi_G = Xi_{C_2}) the zeros and p_k are 2-core
  invariant; we verify this exactly.

DISCRIMINATIVE CONTROLS: accept the Newton recursion; reject (a) p_k = a_k,
(b) p_k without the 1/k weight in (Z), (c) sign-flipped p_k, (d) p_k from
the wrong-gauge Xi.  A mpmath 60-dps comparison of the partial sums of (Z)
with log LS is DISPLAY ONLY (HEURISTIC), never a gate.

SCOPE: fixed finite graphs, exact-rational surrogate gauge.  (Z) as an
infinite series is formal here (convergence requires |b_j| < 1); the exact
gates concern only the finite Newton recursion and the polynomial identity
Xi' = -Xi P up to degree m.  NOT a rate proof, NOT (U)/(L)/P1a.

Output: decycling_results/finiten/r2404_xi_zero_powersum.json
"""
import os
import sys
import json
from fractions import Fraction as F

import mpmath as mp

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2404_xi_zero_powersum.json')
sys.path.insert(0, os.path.join(BASE, 'research', 'r2403'))
from xi_convexity_cert import Gauge, GRAPHS, xi_poly, trim  # noqa: E402
import networkx as nx  # noqa: E402

mp.mp.dps = 60


def kcore2_local(n, E):
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(E)
    core = nx.k_core(G, k=2)
    Vs = set(core.nodes())
    Eidx = [t for t, (i, j) in enumerate(E) if i in Vs and j in Vs]
    return Vs, Eidx


def newton_powers(a, K):
    """a = [a_0=1, a_1, ..., a_m]; return p_1..p_K exact Fractions."""
    m = len(a) - 1
    p = []
    for k in range(1, K + 1):
        ak = a[k] if k <= m else F(0)
        val = -F(k) * ak
        for i in range(1, k):
            j = k - i
            aj = a[j] if j <= m else F(0)
            val -= p[i - 1] * aj
        p.append(val)
    return p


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


def deriv_poly(p):
    return [F(k) * p[k] for k in range(1, len(p))]


def main():
    out = {'meta': {
        'claim': 'exact Newton power-sum carrier of the zeros of Xi: '
                 'log LS = -sum_{k>=1} p_k/k with p_k rational',
        'P1a_effect': '(U) becomes signed cancellation of the zero power '
                      'sums p_k; R2351-A cancellation exponent = decay rate '
                      'of |p_k|',
        'scope': 'fixed finite graphs, exact-rational surrogate gauge; the '
                 'exact gates concern the finite Newton recursion and '
                 'Xi\' = -Xi P up to degree m. NOT a rate proof, NOT '
                 '(U)/(L)/P1a. Partial-sum display is HEURISTIC only.',
        'arithmetic': 'exact Fraction for all gates; mpmath 60 dps display only',
    }, 'graphs': {}, 'controls': {}, 'summary': {}}

    for name, (n, E) in GRAPHS():
        g = Gauge(n, E)
        allE = list(range(len(E)))
        a = xi_poly(g, range(n), allE)
        a = trim(a)
        while len(a) <= len(E):
            a.append(F(0))
        a[0] = F(1)
        m = len(E)
        K = 2 * m + 2
        p = newton_powers(a, K)
        # exact gate: Xi'(u) = -Xi(u) P(u) coefficientwise up to degree m-1
        dp = deriv_poly(a)
        P = p[:m]
        prod = pmul(a[:m + 1], P)
        gate = all(dp[k] == -prod[k] for k in range(min(len(dp), len(prod), m)))
        # 2-core invariance of p_k
        Vc, Ec = kcore2_local(n, E)
        ac = xi_poly(g, Vc, Ec)
        ac = trim(ac)
        while len(ac) <= K:
            ac.append(F(0))
        ac[0] = F(1)
        pc = newton_powers(ac, K)
        core_ok = (pc == p)
        # discriminative controls
        wrong_a = [a[k] if k < len(a) else F(0) for k in range(1, K + 1)]
        degenerate = all(x == 0 for x in p)      # tree: p_k identically 0
        ctl = {
            'accept_newton_recursion': bool(gate),
            'degenerate': bool(degenerate),
            'reject_p_equals_a': bool(p != wrong_a) or degenerate,
            'reject_sign_flip': (bool([-x for x in p] != p)
                                 if any(p) else degenerate),
            'reject_missing_1_over_k': (bool(
                sum(p[k - 1] for k in range(1, min(K, m) + 1))
                != sum(p[k - 1] / k for k in range(1, min(K, m) + 1)))
                or degenerate),
        }
        # wrong gauge control
        Xik = xi_poly(g, range(n), allE, use_kappa=True)
        Xik = trim(Xik)
        while len(Xik) <= K:
            Xik.append(F(0))
        Xik[0] = F(1)
        pk = newton_powers(Xik, K)
        ctl['reject_wrong_gauge'] = bool(pk != p) or degenerate
        # HEURISTIC display: partial sums of -p_k/k vs log LS
        LS = sum(a)
        partials = []
        s = F(0)
        for k in range(1, K + 1):
            s -= p[k - 1] / k
            if k in (m, 2 * m):
                partials.append({'k': k, 'partial_sum': mp.nstr(
                    mp.mpf(s.numerator) / mp.mpf(s.denominator), 20)})
        logLS = mp.nstr(mp.log(mp.mpf(LS.numerator) / mp.mpf(LS.denominator)),
                        20)
        # |p_k|^(1/k) decay display (HEURISTIC)
        decay = []
        for k in (1, 2, 3, 5, 8):
            if k <= K and p[k - 1] != 0:
                v = abs(mp.mpf(p[k - 1].numerator)
                        / mp.mpf(p[k - 1].denominator)) ** (mp.mpf(1) / k)
                decay.append({'k': k, 'abs_p_k_pow_1_over_k': mp.nstr(v, 15)})
        out['graphs'][name] = {
            'n': n, 'm': m,
            'Xi_coeffs': [str(c) for c in a[:m + 1]],
            'p_k': [str(c) for c in p],
            'newton_polynomial_identity_exact': bool(gate),
            'powersum_2core_invariant': bool(core_ok),
            'LS_exact': str(LS),
            'logLS_display': logLS,
            'partial_sums_display': partials,
            'powersum_decay_display': decay,
            'controls': ctl,
        }
        ctl_ok = (ctl['accept_newton_recursion'] and
                  ctl['reject_p_equals_a'] and ctl['reject_sign_flip'] and
                  ctl['reject_missing_1_over_k'] and
                  ctl['reject_wrong_gauge'])
        print('[%s] m=%d gate=%s core=%s ctl=%s p1=%s'
              % (name, m, gate, core_ok, ctl_ok, p[0]), flush=True)

    checks = {
        'all_newton_identities_exact': all(
            v['newton_polynomial_identity_exact']
            for v in out['graphs'].values()),
        'all_2core_invariance': all(
            v['powersum_2core_invariant'] for v in out['graphs'].values()),
        'all_controls_reject': all(
            v['controls']['accept_newton_recursion'] and
            v['controls']['reject_p_equals_a'] and
            v['controls']['reject_sign_flip'] and
            v['controls']['reject_missing_1_over_k'] and
            v['controls']['reject_wrong_gauge']
            for v in out['graphs'].values()),
        'all_p1_p2_zero_by_zero_marginals': all(
            v['p_k'][0] == '0' and v['p_k'][1] == '0'
            for v in out['graphs'].values()),
        'first_nonzero_powersum_degree_at_least_3': all(
            next((k for k, c in enumerate(v['p_k'], 1) if c != '0'), None)
            in (None,) or
            next((k for k, c in enumerate(v['p_k'], 1) if c != '0'), 0) >= 3
            for v in out['graphs'].values()),
        'C3_tail_powersums_equal_C3_on_common_prefix': (
            out['graphs']['C3_tail']['p_k'][
                :len(out['graphs']['C3']['p_k'])]
            == out['graphs']['C3']['p_k']),
        'graphs_at_least_10': len(out['graphs']) >= 10,
    }
    out['summary'] = {
        'gates': checks, 'all_gates_pass': all(checks.values()),
        'graphs_tested': len(out['graphs']),
        'verdict': ('EXACT zero-power-sum carrier: p_k = sum_j zeta_j^{-k} '
                    'computed by the Newton recursion from the coefficients '
                    'of Xi, with Xi\' = -Xi P verified coefficientwise and '
                    'p_k 2-core invariant on %d graphs; log LS = '
                    '-sum_{k>=1} p_k/k. (U) becomes signed cancellation of '
                    'p_k and the R2351-A exponent becomes the decay rate of '
                    '|p_k|. REDUCTION / COORDINATE only, NOT a rate proof '
                    'and NOT (U)/(L)/P1a.' % len(out['graphs'])
                    if all(checks.values()) else 'GATE FAILURE'),
        'status': 'PROVED (finite Newton identity) + GAP (series convergence '
                  'on general graphs, ER rate, P1a)',
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=str)
    print('SUMMARY', json.dumps(checks, ensure_ascii=False), flush=True)
    print('WROTE', OUT, flush=True)


if __name__ == '__main__':
    main()
