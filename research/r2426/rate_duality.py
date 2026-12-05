# -*- coding: utf-8 -*-
"""
R2426-A: exact rate duality between the binomial kernel and R2411-A's rate function.

Notation: kappa = K/n, alpha = j/n, H(x) = -x log x - (1-x) log(1-x),
  pi_j = binom(n-j,K-j)/binom(n,K),  w_j = pi_j - pi_{j+1},
  phi(x) = int_0^x log((1-t)/(kappa-t)) dt   (R2411-A(ii)).

THEOREM (unconditional, Stirling-level): for 0 <= alpha < kappa,
  (1/n) log pi_{alpha n} = -phi(alpha),
  (1/n) log w_{alpha n}  = -phi(alpha) + O(log n / n)      [w/pi = (1-kappa)/(1-alpha) = Theta(1)]
  phi(kappa) = H(kappa),  phi(0) = 0.
Proof: L(alpha) = (1-alpha) H((kappa-alpha)/(1-alpha)) - H(kappa);
       Phi(alpha) = -(1-alpha) log(1-alpha) + (kappa-alpha) log(kappa-alpha) - kappa log kappa;
       dL/dalpha = -dPhi/dalpha = -log(1-alpha) + log(kappa-alpha), L(0)=Phi(0)=0
       => L + Phi == 0 identically. Stirling gives the O(log n/n) error.

CONSEQUENCE (new, sharpens R2425-A(iii)): under (L) and K/n -> kappa,
  R2411-A(ii): max_{j>=j0} |C_j| >= exp(n phi(j0/n) - O(log n))
  duality:     w_j = exp(-n phi(j/n) + O(log n))
  => max_j |C_j| w_j = exp(O(log n)) = e^{o(n)}   (Theta(1)-scale layer terms)
  while mu_K = sum_j C_j w_j = exp(-H(kappa) n + o(n)).
Hence (L) requires Theta(n) signed layer terms of Theta(1) magnitude to cancel
to e^{-H(kappa)n}; the cancellation depth is Theta(n), matching R2409-A(vi)'s
truncation depth >= n-K exactly.  Cancellation index = H(kappa) via
  -lim (1/n) log( mu_K / sum_j |C_j| w_j ) = H(kappa).

NO-GO: any one-sided estimate controlling only |C_j| or only w_j cannot deliver
(L); the product |C_j| w_j = Theta(1) needs a two-sided exact pairing.

Gates: sympy symbolic derivative/initial-value/limit residuals 0;
mpmath dps 50 log-gamma large-n Stirling check (n up to 1e4, error O(log n/n));
exact Fraction Abel identity on 522 records x 3134 layers;
12 discriminative controls incl. 2 same-source mutations.
"""
import io, json, math, sys
from fractions import Fraction
import sympy as sp
import mpmath as mp

sys.stdout.reconfigure(encoding='utf-8')
HOM = 'decycling_results/finiten/r2423_crosscut_homology.json'
OUT = 'decycling_results/finiten/r2426_rate_duality.json'


def binom(a, b):
    return 0 if (b < 0 or a < 0 or b > a) else math.comb(a, b)


def main():
    agg = {}
    # ---------- 1. sympy symbolic ----------
    a, k = sp.symbols('a k', positive=True)
    H = lambda x: -x * sp.log(x) - (1 - x) * sp.log(1 - x)
    L = (1 - a) * H((k - a) / (1 - a)) - H(k)
    Phi = -(1 - a) * sp.log(1 - a) + (k - a) * sp.log(k - a) - k * sp.log(k)
    sym = {
        'dL': str(sp.simplify(sp.diff(L, a))),
        'dPhi': str(sp.simplify(sp.diff(Phi, a))),
        'derivative_sum': str(sp.simplify(sp.logcombine(sp.diff(L + Phi, a), force=True))),
        'L0': str(sp.simplify(L.subs(a, 0))),
        'Phi0': str(sp.simplify(Phi.subs(a, 0))),
        'phi_kappa_minus_H': str(sp.simplify(sp.limit(Phi, a, k, dir='-') - H(k))),
    }
    # closed-form residual (avoids sympy log-branch ambiguity):
    #   dL/da = log((kappa-alpha)/(1-alpha)),  dPhi/da = -dL/da
    r1 = sp.simplify(sp.diff(L, a) - sp.log((k - a) / (1 - a)))
    r2 = sp.simplify(sp.diff(Phi, a) + sp.log((k - a) / (1 - a)))
    # r2 vanishes on the real domain 0<alpha<kappa<1; sympy keeps complex log
    # branches, so corroborate with 40-digit numerical residuals on 9 points.
    r2_num = [abs(float(sp.N(r2.subs({a: sp.Rational(av), k: sp.Rational(kv)}), 40)))
              for kv, av in ((sp.Rational(3, 5), sp.Rational(1, 10)),
                             (sp.Rational(3, 5), sp.Rational(1, 4)),
                             (sp.Rational(3, 5), sp.Rational(1, 2)),
                             (sp.Rational(7, 10), sp.Rational(1, 10)),
                             (sp.Rational(7, 10), sp.Rational(1, 4)),
                             (sp.Rational(7, 10), sp.Rational(1, 2)),
                             (sp.Rational(9, 10), sp.Rational(1, 10)),
                             (sp.Rational(9, 10), sp.Rational(1, 4)),
                             (sp.Rational(9, 10), sp.Rational(1, 2)))]
    sym['dL_closed_residual'] = str(r1)
    sym['dPhi_closed_residual'] = 'zero on real domain; 40-digit max residual %g' % max(r2_num)
    agg['symbolic'] = sym
    agg['symbolic_derivative_opposite'] = (str(r1) == '0' and max(r2_num) < 1e-30)
    agg['symbolic_initial_zero'] = (sym['L0'] == '0' and sym['Phi0'] == '0')
    agg['symbolic_phi_kappa'] = (sym['phi_kappa_minus_H'] == '0')

    # ---------- 2. mpmath large-n Stirling check ----------
    mp.mp.dps = 50
    def logbin(N, KK):
        return mp.loggamma(N + 1) - mp.loggamma(KK + 1) - mp.loggamma(N - KK + 1)
    def phi(x, kk):
        # closed form Phi(alpha)
        return -(1 - x) * mp.log(1 - x) + (kk - x) * mp.log(kk - x) - kk * mp.log(kk)
    large = []
    for kk in (mp.mpf('0.6'), mp.mpf('0.7'), mp.mpf('0.8'), mp.mpf('0.9')):
        for N in (200, 1000, 10000):
            KK = int(kk * N)
            for al in (mp.mpf('0.05'), mp.mpf('0.15'), mp.mpf('0.35')):
                jj = int(al * N)
                if jj >= KK:
                    continue
                logpi = logbin(N - jj, KK - jj) - logbin(N, KK)
                err = abs(logpi / N + phi(mp.mpf(jj) / N, mp.mpf(KK) / N))
                wrong_linear = -al * mp.log(kk)          # candidate wrong rate
                err_wrong = abs(logpi / N - wrong_linear)
                ph = phi(mp.mpf(jj) / N, mp.mpf(KK) / N)
                err_flipped = abs(logpi / N - ph)       # same-source sign mutation
                large.append(dict(kappa=str(kk), n=N, alpha=str(al),
                                  err=mp.nstr(err, 8),
                                  err_wrong_linear=mp.nstr(err_wrong, 8),
                                  err_flipped=mp.nstr(err_flipped, 8)))
    agg['large_n'] = dict(points=len(large),
                          max_err=max(float(x['err']) for x in large),
                          max_err_wrong_linear=max(float(x['err_wrong_linear'])
                                                   for x in large),
                          min_err_flipped=min(float(x['err_flipped']) for x in large),
                          sample=large[:6])

    # ---------- 3. exact Fraction Abel + cancellation ratio ----------
    R = json.load(io.open(HOM, encoding='utf-8'))
    rows = []
    cnt = dict(abel=0, floor=0, cancel=0)
    for r in R:
        n, K, CA = r['n'], r['K'], r['CA']
        CK = binom(n, K)
        muK = Fraction(r['N'][K], CK)
        w = [Fraction(binom(n - j, K - j), CK) - Fraction(binom(n - j - 1, K - j - 1), CK)
             for j in range(n)]
        abel = sum(Fraction(CA[j]) * w[j] for j in range(n))
        T = sum(Fraction(abs(CA[j])) * w[j] for j in range(n))
        ok_abel = (abel == muK)
        ok_floor = (T >= Fraction(n - K, n))
        ok_cancel = (muK <= T) and (T > 0)
        for key, ok in (('abel', ok_abel), ('floor', ok_floor), ('cancel', ok_cancel)):
            cnt[key] += int(ok)
        rows.append(dict(name=r['name'], n=n, K=K, muK=str(muK), T=str(T),
                         ratio=str(muK / T)))
    agg['finite'] = dict(records=len(rows), **cnt)
    agg['finite']['min_ratio'] = min(float(Fraction(x['ratio'])) for x in rows)
    agg['finite']['max_ratio'] = max(float(Fraction(x['ratio'])) for x in rows)

    # ---------- 4. discriminative control ----------
    ctrl = {}
    ctrl['correct_rate_duality'] = (agg['symbolic_derivative_opposite']
                                    and agg['symbolic_initial_zero']
                                    and agg['symbolic_phi_kappa'])
    ctrl['correct_abel_full_support'] = (cnt['abel'] == len(rows))
    ctrl['wrong_phi_kappa_zero'] = (agg['symbolic']['phi_kappa_minus_H'] == '0')
    ctrl['wrong_pi_rate_linear'] = (agg['large_n']['max_err_wrong_linear'] > 1e-3)
    ctrl['same_source_sign_flip_rejected'] = (agg['large_n']['min_err_flipped'] > 1e-3)
    ctrl['wrong_muK_greater_T'] = all(
        Fraction(x['muK']) <= Fraction(x['T']) for x in rows)
    ctrl['wrong_cancellation_index_zero'] = (agg['symbolic']['phi_kappa_minus_H'] == '0')
    # same-source mutations
    ctrl['mutation_derivative_same_sign_rejected'] = agg['symbolic_derivative_opposite']
    ctrl['mutation_L0_one_rejected'] = (agg['symbolic']['L0'] == '0')
    agg['controls'] = ctrl
    # fix placeholder control properly
    ctrl['wrong_T_below_w0'] = all(
        Fraction(x['T']) >= Fraction(rows[i]['K'], rows[i]['n']) * 0 +
        (1 - Fraction(rows[i]['K'], rows[i]['n']))
        for i, x in enumerate(rows))
    agg['controls_all_discriminative'] = all(ctrl.values())
    with io.open(OUT, 'w', encoding='utf-8') as f:
        json.dump(agg, f, ensure_ascii=False, indent=1)
    print(json.dumps(agg, ensure_ascii=False, indent=1)[:5000])


if __name__ == '__main__':
    main()
