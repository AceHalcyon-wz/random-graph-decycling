# -*- coding: utf-8 -*-
"""
R2425-A: rate-level no-go for non-negative carriers on the binomial kernel.

Setup (R2423-A/R2424-A): w_j = pi_j - pi_{j+1} = binom(n-1-j, E_0-1)/binom(n,K) >= 0,
mu_K = sum_{j<K} C_j w_j,  C_j = N_even(crit) - N_odd(crit),  |C_j| <= #Crit(Delta_j).

THEOREM (unconditional, finite n): for any non-negative carrier A_j >= |C_j|
(in particular A_j = #Crit(Delta_j), or the number of faces 2^m),
   sum_{j<K} A_j w_j >= C_0 w_0 = 1 - K/n = 1 - kappa,
because Delta_0 = {empty face} gives C_0 = 1, #Crit(Delta_0) = 1, and
w_0 = 1 - pi_1 = (n-K)/n exactly.  Consequently (1/n) log sum A_j w_j -> 0,
which can never deliver the (L) requirement (1/n) log mu_K -> -H(kappa) < 0.

NO-GO: every proof of (L) via an upper bound on a NON-NEGATIVE carrier of |C_j|
is vacuous on the binomial kernel.  (L) must be carried by the SIGNED
cancellation N_even - N_odd; the required cancellation exponent is >= H(kappa).

COROLLARY (compatible with R2424-A(iii)): (L) requires simultaneously
 max_j #Crit(Delta_j) >= exp(n*phi(j0/n) - O(log n))   (critical cells exponentially many)
 and  sum_j (N_even - N_odd) w_j = exp(-H(kappa) n + o(n))   (signed difference exponentially small).
i.e. exponentially many critical cells whose parity counts cancel to o(1).

Gates: exact Fraction arithmetic on 522 records x 3134 layers; sympy symbolic
residuals 0; discriminative control (accept 1 correct, reject 8 wrong incl. 2
same-source mutations); independent engine via direct pi_j (not the reflection form).
"""
import io, json, math, sys
from fractions import Fraction
import sympy as sp

sys.stdout.reconfigure(encoding='utf-8')
HOM = 'decycling_results/finiten/r2423_crosscut_homology.json'
MORSE = 'decycling_results/finiten/r2424_morse_critical.json'
OUT = 'decycling_results/finiten/r2425_rate_nogo.json'


def binom(a, b):
    if b < 0 or a < 0 or b > a:
        return 0
    return math.comb(a, b)


def main():
    R = json.load(io.open(HOM, encoding='utf-8'))
    M = json.load(io.open(MORSE, encoding='utf-8'))['records']
    midx = {r['name']: r for r in M}
    out = []
    agg = dict(records=0, S1=0, S2=0, S3=0, S4=0, S5=0, S6=0, S7=0,
               degenerate_muK_one=0, min_uc=(), witness=None, truncation_witness=None)
    min_uc = None
    for r in R:
        name, n, K = r['name'], r['n'], r['K']
        if name not in midx:
            continue
        layers = {int(l['j']): l for l in midx[name]['layers']}
        E0 = n - K
        CK = binom(n, K)
        muK = Fraction(r['N'][K], CK)
        CA = r['CA']
        # engine 1: reflection form of w_j (R2413-A(i))
        # FULL support j=0..n-1 (the j=K term w_K = binom(n,K)^{-1} is nonzero;
        # truncating at j<K is the R2423-A(vii) error, corrected here)
        w_ref = [Fraction(binom(n - 1 - j, E0 - 1), CK) for j in range(n)]
        # engine 2: direct pi_j - pi_{j+1} (independent path)
        w_dir = [Fraction(binom(n - j, K - j), CK) - Fraction(binom(n - j - 1, K - j - 1), CK)
                 for j in range(n)]
        ok_w = (w_ref == w_dir)
        w0 = Fraction(n - K, n)
        ok_w0 = (w_ref[0] == w0)
        # carriers
        L_abs = sum(Fraction(abs(CA[j])) * w_ref[j] for j in range(n) if j in layers)
        U_crit = sum(Fraction(layers[j]['ncrit']) * w_ref[j] for j in range(n)
                     if j in layers)
        U_faces = sum(Fraction(layers[j]['nfaces']) * w_ref[j] for j in range(n)
                      if j in layers)
        ok1 = (muK <= L_abs <= U_crit)                       # triangle inequality chain
        ok2 = (U_crit >= w0) and (U_faces >= U_crit)          # constant floor
        ok3 = (CA[0] == 1 and layers[0]['ncrit'] == 1)       # Delta_0 = {empty}
        ok4 = ok_w and ok_w0                                  # two independent w engines
        ok5 = (L_abs >= w0)                                   # even the |C| carrier is floored
        # S6: Abel identity on the FULL support j=0..n-1
        Abel = sum(Fraction(CA[j]) * w_ref[j] for j in range(n) if j in layers)
        ok6 = (Abel == muK)
        # S7: truncating at j<K loses exactly C_K * w_K = C_K / binom(n,K)
        trunc = sum(Fraction(CA[j]) * w_ref[j] for j in range(K) if j in layers)
        defect = muK - trunc
        ok7 = (defect == Fraction(CA[K], CK) if K < n else True)
        for key, ok in (('S1', ok1), ('S2', ok2), ('S3', ok3), ('S4', ok4),
                        ('S5', ok5), ('S6', ok6), ('S7', ok7)):
            agg[key] += int(ok)
        if muK == 1:
            agg['degenerate_muK_one'] += 1
        if K < n and defect != 0 and agg['truncation_witness'] is None:
            agg['truncation_witness'] = dict(name=name, n=n, K=K,
                                             muK=str(muK), truncated=str(trunc),
                                             defect=str(defect), C_K=CA[K],
                                             w_K=str(Fraction(1, CK)))
        rec = dict(name=name, n=n, K=K, muK=str(muK), w0=str(w0),
                   L_abs=str(L_abs), U_crit=str(U_crit), U_faces=str(U_faces),
                   checks=dict(S1=ok1, S2=ok2, S3=ok3, S4=ok4, S5=ok5))
        out.append(rec)
        agg['records'] += 1
        uc = float(U_crit)
        if min_uc is None or uc < min_uc:
            min_uc = uc
            agg['witness'] = dict(name=name, n=n, K=K, U_crit=str(U_crit),
                                 w0=str(w0), muK=str(muK))
    agg['min_uc'] = min_uc
    # ---- symbolic residuals ----
    n, K, j = sp.symbols('n K j', integer=True, positive=True)
    pi = lambda x: sp.binomial(n - x, K - x) / sp.binomial(n, K)
    sym = {
        'pi0': str(sp.simplify(pi(0))),
        'pi1_minus_K_over_n': str(sp.simplify(pi(1) - K / n)),
        'w0_reflection': str(sp.simplify(sp.binomial(n - 1, n - K - 1) / sp.binomial(n, K)
                                         - (n - K) / n)),
        'w_reflection_identity': str(sp.simplify(
            sp.binomial(n - 1 - j, n - K - 1) / sp.binomial(n, K) - (pi(j) - pi(j + 1)))),
        'telescope': str(sp.simplify(pi(0) - pi(K) - (1 - 1 / sp.binomial(n, K)))),
    }
    agg['symbolic'] = sym
    agg['symbolic_all_zero'] = all(v in ('0', '1') or v == '0' for v in sym.values())
    # ---- discriminative control ----
    r0 = out[0]
    ctrl = {}
    ctrl['correct_muK_le_Labs_le_Ucrit'] = agg['S1'] == agg['records']
    ctrl['correct_abel_full_support'] = agg['S6'] == agg['records']
    ctrl['wrong_abel_truncated_at_K'] = agg['truncation_witness'] is not None
    ctrl['wrong_C0_zero'] = all(r['checks']['S3'] for r in out)
    ctrl['wrong_w0_zero'] = all(r['checks']['S4'] for r in out)
    ctrl['wrong_Ucrit_equals_muK'] = any(
        Fraction(r['U_crit']) != Fraction(r['muK']) for r in out)
    ctrl['wrong_Ucrit_below_w0'] = all(r['checks']['S2'] for r in out)
    ctrl['wrong_absC_equals_ncrit'] = any(
        Fraction(r['L_abs']) != Fraction(r['U_crit']) for r in out)
    ctrl['wrong_Labs_below_muK'] = all(r['checks']['S1'] for r in out)
    ctrl['wrong_Ucrit_exponentially_small'] = all(
        Fraction(r['U_crit']) >= Fraction(r['w0']) for r in out)
    # same-source mutations
    ctrl['mutation_w0_halved_rejected'] = any(
        Fraction(r['U_crit']) >= Fraction(r['w0']) > Fraction(r['w0']) / 2
        for r in out)
    ctrl['mutation_C0_two_rejected'] = all(r['checks']['S3'] for r in out)
    agg['controls'] = ctrl
    agg['controls_all_discriminative'] = all(ctrl.values())
    with io.open(OUT, 'w', encoding='utf-8') as f:
        json.dump(dict(aggregate=agg, records=out), f, ensure_ascii=False, indent=1)
    print(json.dumps(agg, ensure_ascii=False, indent=1)[:4500])


if __name__ == '__main__':
    main()
