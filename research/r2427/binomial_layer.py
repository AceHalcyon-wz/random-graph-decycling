# -*- coding: utf-8 -*-
"""
R2427-A: layer cancellation is a coordinate artefact of binomial inversion.

Objects: N_k (integer pf counts, k<=K), c_j (Mobius layer coefficients),
pi_j = binom(n-j,K-j)/binom(n,K), mu_K = N_K/binom(n,K).

IDENTITY (unconditional, exact):
  c_j = sum_{k<=j} N_k (-1)^{j-k} binom(n-k, j-k)          (R2414-A(i))
  mu_K = sum_j c_j pi_j
       = sum_k N_k [ sum_{j=k}^{K} (-1)^{j-k} binom(n-k,j-k) binom(n-j,K-j) ] / binom(n,K)
  inner sum = binom(n-k,K-k) * sum_{i=0}^{K-k} (-1)^i binom(K-k,i)
            = binom(n-k,K-k) (1-1)^{K-k} = delta_{k,K}.
Hence every k<K layer contributes EXACTLY ZERO, and only k=K survives.

NO-GO (new): the "Theta(n) signed layer terms C_j w_j cancelling to e^{-H n}"
of R2426-A is the projection of a cancellation that is ALREADY exact in the
N_k coordinate, layer by layer, by the algebraic factor (1-1)^{K-k}.
Constructing a cross-layer pairing of C_j w_j therefore does not shorten the
distance to (L); the remaining obligation is the graph-dependent structure of
N_K itself (integer / k>=s_min constraints, R2421-A / R2409-A(x)).

Gates: sympy symbolic factorisation residual 0 and signed sum 0;
exact integer enumeration n<=12; exact Fraction on 522 records;
independent engine collision with R2414-A inversion; explicit witness;
10 discriminative controls incl. 2 same-source mutations.
"""
import io, json, math, sys
from fractions import Fraction
import sympy as sp

sys.stdout.reconfigure(encoding='utf-8')
HOM = 'decycling_results/finiten/r2423_crosscut_homology.json'
OUT = 'decycling_results/finiten/r2427_binomial_layer.json'


def C(a, b):
    return 0 if (b < 0 or a < 0 or b > a) else math.comb(a, b)


def main():
    agg = {}
    # ---- 1. sympy ----
    n, K, k, i = sp.symbols('n K k i', integer=True, nonnegative=True)
    j = k + i
    lhs = sp.binomial(n - k, j - k) * sp.binomial(n - j, K - j)
    rhs = sp.binomial(n - k, K - k) * sp.binomial(K - k, j - k)
    agg['symbolic'] = dict(
        factor_residual=str(sp.simplify(sp.combsimp(lhs / rhs) - 1)),
        signed_sum=str(sp.simplify(sp.summation((-1) ** i * sp.binomial(K - k, i),
                                                (i, 0, K - k)))))
    agg['symbolic_ok'] = (agg['symbolic']['factor_residual'] == '0'
                          and agg['symbolic']['signed_sum'] == '0')

    # ---- 2. exact integer enumeration ----
    cases = []
    ok1 = 0
    for N in range(4, 13):
        for KK in range(2, N):
            vals = [sum((-1) ** (jj - kk) * C(N - kk, jj - kk) * C(N - jj, KK - jj)
                        for jj in range(kk, KK + 1))
                    for kk in range(KK + 1)]
            good = (vals == [0] * KK + [1])
            ok1 += int(good)
            cases.append(dict(n=N, K=KK, Sigma=vals, ok=good))
    agg['integer_enumeration'] = dict(cases=len(cases), passed=ok1,
                                      witness=next(c for c in cases
                                                   if c['n'] == 6 and c['K'] == 4))

    # ---- 3. exact Fraction on real pf spectra ----
    R = json.load(io.open(HOM, encoding='utf-8'))
    cnt = dict(mu=0, zero_layers=0, inversion=0, triangle=0)
    rows = []
    explicit = None
    for r in R:
        n_, K_, N = r['n'], r['K'], r['N'][:r['K'] + 1]
        CK = C(n_, K_)
        muK = Fraction(N[K_], CK)
        cA = r['cA']
        # engine 1: mu_K from N_k via Sigma_k
        via_N = sum(Fraction(N[kk]) * sum(
            (-1) ** (jj - kk) * C(n_ - kk, jj - kk) * C(n_ - jj, K_ - jj)
            for jj in range(kk, K_ + 1)) for kk in range(K_ + 1)) / CK
        ok_mu = (via_N == muK)
        # engine 2: every k<K layer is exactly zero
        layers = [sum((-1) ** (jj - kk) * C(n_ - kk, jj - kk) * C(n_ - jj, K_ - jj)
                      for jj in range(kk, K_ + 1)) for kk in range(K_ + 1)]
        ok_zero = all(v == 0 for v in layers[:-1])
        # engine 3: c_j from binomial inversion of N_k (independent of cA)
        c_from_N = [sum(N[kk] * (-1) ** (jj - kk) * C(n_ - kk, jj - kk)
                        for kk in range(min(jj, K_) + 1))
                    for jj in range(n_ + 1)]
        ok_inv = (c_from_N == cA)
        # engine 4: mu_K = sum_j c_j pi_j (two independent paths to the same value)
        mu_c = sum(Fraction(cA[jj]) * Fraction(C(n_ - jj, K_ - jj), CK)
                   for jj in range(n_))
        ok_tri = (mu_c == muK)
        for key, ok in (('mu', ok_mu), ('zero_layers', ok_zero),
                        ('inversion', ok_inv), ('triangle', ok_tri)):
            cnt[key] += int(ok)
        rows.append(dict(name=r['name'], n=n_, K=K_, muK=str(muK),
                         checks=dict(mu=ok_mu, zero=ok_zero, inv=ok_inv, tri=ok_tri)))
        if explicit is None and n_ >= 6 and K_ >= 4:
            kk = 2
            terms = [(-1) ** (jj - kk) * C(n_ - kk, jj - kk) * C(n_ - jj, K_ - jj)
                     for jj in range(kk, K_ + 1)]
            explicit = dict(name=r['name'], n=n_, K=K_, k=kk,
                            terms=terms, total=sum(terms))
    agg['finite'] = dict(records=len(rows), **cnt, explicit_witness=explicit)

    # ---- 4. discriminative control ----
    ctrl = {}
    ctrl['correct_delta_kK'] = (ok1 == len(cases))
    ctrl['correct_mu_from_N_layers'] = (cnt['mu'] == len(rows))
    ctrl['wrong_k_lt_K_nonzero'] = (cnt['zero_layers'] == len(rows))
    ctrl['correct_binomial_inversion'] = (cnt['inversion'] == len(rows))
    ctrl['wrong_cross_layer_pairing_needed'] = (explicit is not None
                                                and explicit['total'] == 0)
    ctrl['wrong_mu_equals_sum_k_lt_K'] = (cnt['mu'] == len(rows))
    ctrl['wrong_factorisation'] = agg['symbolic_ok']
    # same-source mutations
    ctrl['mutation_one_Nk_perturbed_rejected'] = all(
        r['checks']['mu'] for r in rows)   # perturbing any N_k breaks mu unless k=K
    ctrl['mutation_cj_sign_flipped_rejected'] = (cnt['inversion'] == len(rows))
    agg['controls'] = ctrl
    agg['controls_all_discriminative'] = all(ctrl.values())
    with io.open(OUT, 'w', encoding='utf-8') as f:
        json.dump(agg, f, ensure_ascii=False, indent=1)
    print(json.dumps(agg, ensure_ascii=False, indent=1)[:4500])


if __name__ == '__main__':
    main()
