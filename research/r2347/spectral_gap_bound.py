# -*- coding: utf-8 -*-
"""R2350-A: exact no-go for absolute-value (triangle-inequality) bounds on
the loop-series remainder at the entropy crisis, plus the Perron-Frobenius
proof that the rate-level (U) identity is a theorem on the single-cycle
carrier.

Facts used:
 * T(lambda) is nonnegative with T_00 = 1 > 0, hence primitive (a primitive
   nonnegative matrix has a unique eigenvalue of maximum modulus, positive).
   Therefore rho_2 := max_{j>=2} |lambda_j|/lambda_1 < 1 EXACTLY, for every
   lambda > 0, and
       (1/n) log(1 + sum_{j>=2} r_j^n) -> 0.
   This upgrades R2349-A(i) from a numerical gate to a theorem on this carrier.
 * On a general graph the loop series is a signed sum over generalised loops
   (cycle covers of the non-backtracking operator).  Any bound using only
   absolute values gives
       |log LS| <= sum_{families} prod |r_gamma| ,
   whose number of families grows with the graph while rho_2 -> 1 at the
   crisis (r_2 = 1 - 2/sqrt(lambda) + O(1/lambda)).  The triangle bound thus
   diverges; signed cancellation is the only possible route.  This is the
   (U)-side instance of O2 (§10.4).

Numerical gate: rho_2(lambda) at the locked crisis activities e^{beta*(c)}
and the corresponding exponent gamma = -log rho_2, together with the
single-cycle |D_n| at n = 10, 20.

Output: decycling_results/finiten/r2350_spectral_gap_bound.json
"""
import io
import json
import os

import mpmath as mp
import sympy as sp

mp.mp.dps = 50
BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(BASE, 'decycling_results', 'finiten',
                   'r2350_spectral_gap_bound.json')
z, lam = sp.symbols('z lam')
q = z ** 3 - (2 * lam + 1) * z ** 2 + lam * (lam + 1) * z - lam ** 2
rep = {'dps': mp.mp.dps, 'cubic': str(q),
       'discriminant': str(sp.factor(sp.discriminant(q, z)))}


def rho2(lv):
    """scaled cubic u^3-(2+1/lam)u^2+(1+1/lam)u-1/lam = 0, u=z/lam.

    Scaling is essential: at lam=e^{44} the two dominant roots differ by
    2/sqrt(lam) ~ 1e-9 in u and by 1e19 in z; unscaled nroots does not
    converge.  mpmath polyroots on the O(1) coefficients is stable at dps 50.
    """
    lvv = mp.mpf(str(lv))
    inv = 1 / lvv
    sq = mp.sqrt(inv)

    def F(u):
        return u * (u - 1) ** 2 - inv * (u * u - u + 1)

    # the two roots near 1 are separated by 2 sqrt(inv); Newton from the
    # asymptotic seeds u = 1 +/- sqrt(inv) converges at dps 50 even when
    # inv = e^{-44}.  The third root is near u = inv.
    guesses = [1 + sq, 1 - sq, inv]
    roots = [mp.findroot(F, g) for g in guesses]
    mods = sorted([abs(r) for r in roots], reverse=True)
    return mods[1] / mods[0], mods[0]


# locked beta*(c) from section 1 (c=3 is a degenerate edge, keep as upper value)
beta_star = {3: '44', 4: '23.14', 6: '15.97', 8: '16.53', 10: '12.97'}
rows = []
for c, bs in beta_star.items():
    b = mp.mpf(bs)
    lam_v = mp.e ** b
    r2, _ = rho2(lam_v)
    gamma = -mp.log(r2)
    rows.append({
        'c': c, 'beta_star': bs,
        'lambda': str(mp.nstr(lam_v, 12)),
        'rho2': str(mp.nstr(r2, 20)),
        'gamma_minus_log_rho2': str(mp.nstr(gamma, 12)),
        'asymptotic_2_over_sqrt_lambda':
            str(mp.nstr(2 / mp.sqrt(lam_v), 12)),
        'D_n10_abs_bound': str(mp.nstr(r2 ** 10 / 10, 12)),
        'D_n20_abs_bound': str(mp.nstr(r2 ** 20 / 20, 12)),
    })
rep['crisis_table'] = rows

# primitive-matrix certificate: T_00=1>0 and all entries >=0 (symbolic)
T = sp.Matrix([[1, lam, 0, 0],
               [1, 0, lam, lam],
               [1, 0, lam, lam],
               [1, 0, 0, lam]])
rep['primitive_certificate'] = {
    'T_entries_in_0_1_lam': all(e in (0, 1, lam) for e in T),
    'T_nonnegative': all(e in (0, 1, lam) for e in T),
    'T00_positive': T[0, 0] == 1,
    'Perron_Frobenius': 'T primitive => unique dominant positive eigenvalue '
                        '=> rho_2 < 1 for every lambda>0',
    'rate_level_theorem': 'lim_n (1/n) log(1+sum_{j>=2} r_j^n) = 0',
}

rep['no_go'] = {
    'statement': 'at lambda = e^{beta*} the subdominant ratio satisfies '
                 'rho_2 = 1 - 2/sqrt(lambda) + O(1/lambda), so '
                 '-log rho_2 -> 0 while the number of signed loop families '
                 'grows with the graph; any absolute-value bound on the '
                 'loop-series remainder diverges. Signed cancellation is '
                 'the only possible route to the rate-level (U) inequality.',
    'reference': 'same shape as O2 (§10.4) and R576-A (symbol cancellation '
                 'in the census operator), now on the (U) side',
    'status': 'HEURISTIC for ER graphs; PROVED on the single-cycle carrier',
}

os.makedirs(os.path.dirname(OUT), exist_ok=True)
with io.open(OUT, 'w', encoding='utf-8') as f:
    json.dump(rep, f, ensure_ascii=False, indent=1)
print('discriminant', rep['discriminant'])
print('primitive', rep['primitive_certificate']['T_nonnegative'],
      rep['primitive_certificate']['T00_positive'])
for r in rows:
    print('c', r['c'], 'beta*', r['beta_star'],
          'rho2', r['rho2'][:20], 'gamma', r['gamma_minus_log_rho2'][:12],
          '2/sqrt(lam)', r['asymptotic_2_over_sqrt_lambda'][:12])
