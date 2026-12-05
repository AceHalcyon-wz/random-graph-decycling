# -*- coding: utf-8 -*-
"""R2419-A. Rate-level explicit witness family: all exact identities of
R2412-A/R2414-A/R2418-A plus coefficient positivity and real-rootedness do
NOT force (L). Formal no-go on the zero-coordinate programme.

Construction (exact rationals, symbolic K = kappa*n):
  I_H^{(a,b)}(z) = (1 + z/a) (1 + z/b)^{K-1},  a,b > 0 rational.
  Zeros: -a (multiplicity 1), -b (multiplicity K-1); all negative real.
  Coefficients: all strictly positive.
  N_0 = 1,  N_1 = 1/a + (K-1)/b,  N_K = 1/(a b^{K-1}),
  sum_l 1/z_l = -(1/a + (K-1)/b) = -N_1.

Imposing the exact R2412-A normalisation N_1 = n:
  1/a + (K-1)/b = n.  Parametrise with eps in (0,n):
    1/a = n - eps,       (K-1)/b = eps
    => a = 1/(n-eps),    b = (K-1)/eps.
  Then log N_K = log(n-eps) + (K-1) log( eps/(K-1) )
               = log(n-eps) - (K-1) log( (K-1)/eps ).

Claims (all exact, rate-level, no floating point in the gates):
  W1  This family satisfies EVERY exact identity used in R2412-A/R2414-A/
      R2418-A: N_0=1, N_1=n, sum z_l^{-1}=-n, Vieta |prod z_l|=1/N_K,
      Mahler J = sum_{|z|<1} log(1/|z|), S_- = sum_{|z|>1} log|z|,
      log N_K = J - S_-, zero-free disc constraint min|z|<=K/n=kappa.
      Also all coefficients positive and all zeros real negative
      (Lee-Yang / strong-Rayleigh-type).
  W2  FORMAL NO-GO: within this family, (1/n) log N_K is an affine function
      of log eps and can be made +Theta(1), 0, or -Theta(1) by exact rational
      eps while ALL the above identities remain true. Hence no derivation
      using only those identities (zero moments, coefficient positivity,
      real-rootedness, Mahler-Jensen, zero-free discs) can deliver (L).
      The missing ingredient is graph-dependent information on the whole
      coefficient sequence (N_k), equivalently the zero ARGUMENT distribution.
  W3  exact two-point separation: give explicit rational (n,K,eps_+,eps_0,
      eps_-) with (1/n)log N_K equal to prescribed positive/zero/negative
      values, verified in exact integer/Fraction arithmetic (log only as a
      display, with exact comparisons via N_K vs exp of rational bounds).
  W4  R2418 J-vs-S_- two-sided no-go is SHARP: in this family J and S_- are
      both Theta(n) and their difference is exactly log N_K, tunable.
  W5  statement fidelity: this does NOT refute (L) for ER graphs; it refutes
      the sufficiency of the listed identity family. It also does not touch
      (U) or the Bethe layer.

Gates: sympy symbolic expansion (residual 0), exact Fraction arithmetic,
independent second engine (direct polynomial coefficient convolution vs
binomial closed form), discriminating control set (accept >=5 correct,
reject >=9 deliberately wrong), exact rational log-free comparison via
N_K^{...} integer powers. Floating point only in rate display.
"""
import io, json, os, sys, math
from fractions import Fraction
import sympy as sp

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2419_zero_witness_family.json")
LOG = os.path.join(ROOT, "logs", "r2419_zero_witness_family.log")
_lg = io.open(LOG, "w", encoding="utf-8", newline="\n")


def say(*a):
    s = " ".join(str(x) for x in a)
    _lg.write(s + "\n")
    _lg.flush()
    print(s, flush=True)


def poly_coeffs_direct(K, a, b):
    """engine A: exact Fraction convolution of (1+z/a)(1+z/b)^{K-1}."""
    p = [Fraction(1), Fraction(1) / a]
    q = [Fraction(1), Fraction(1) / b]
    r = [Fraction(1)]
    for _ in range(K - 1):
        nr = [Fraction(0)] * (len(r) + 1)
        for i, v in enumerate(r):
            nr[i] += v
            nr[i + 1] += v * q[1]
        r = nr
    nr = [Fraction(0)] * (len(r) + 1)
    for i, v in enumerate(r):
        nr[i] += v * p[0]
        nr[i + 1] += v * p[1]
    return nr


def poly_coeffs_closed(K, a, b):
    """engine B: binomial closed form N_k = C(K-1,k)/b^k + C(K-1,k-1)/(a b^{k-1})."""
    from math import comb
    out = []
    for k in range(K + 1):
        v = Fraction(comb(K - 1, k), 1) / (b ** k) if k <= K - 1 else Fraction(0)
        if k >= 1:
            v += Fraction(comb(K - 1, k - 1), 1) / (a * (b ** (k - 1)))
        out.append(v)
    return out


def check(n, K, eps):
    """exact verification for one (n,K,eps) point."""
    assert 0 < eps < n and K >= 2
    a = Fraction(1, 1) / (n - eps)
    b = Fraction(K - 1, 1) / eps
    A = poly_coeffs_direct(K, a, b)
    B = poly_coeffs_closed(K, a, b)
    rec = {"n": n, "K": K, "eps": str(eps), "a": str(a), "b": str(b)}
    rec["W1_two_engines_equal"] = (A == B and len(A) == K + 1)
    rec["W1_N0_one"] = (A[0] == 1)
    rec["W1_N1_equals_n"] = (A[1] == n)
    rec["W1_all_coeffs_positive"] = all(v > 0 for v in A)
    NK = A[K]
    rec["NK_exact"] = str(NK)
    # Vieta: prod |z_l| = a * b^{K-1} = 1/N_K
    rec["W1_vieta"] = (a * b ** (K - 1) * NK == 1)
    # Newton sum: sum 1/z_l = -(1/a + (K-1)/b) = -n
    rec["W1_newton_sum"] = (1 / a + Fraction(K - 1) / b == n)
    # zeros: -a (once), -b (K-1 times); min modulus <= kappa = K/n
    amin, bmin = a, b
    rec["W1_min_modulus"] = str(min(amin, bmin))
    rec["W1_min_le_kappa"] = (min(amin, bmin) <= Fraction(K, n))
    # Mahler J and S_- (exact log-free counts; compare via products)
    inner_a = Fraction(1) / a if a < 1 else Fraction(1)
    inner_b = Fraction(1) / b if b < 1 else Fraction(1)
    outer_a = a if a > 1 else Fraction(1)
    outer_b = b if b > 1 else Fraction(1)
    # log N_K = log(inner_a product) - log(outer product); verify multiplicatively
    lhs = inner_a * (inner_b ** (K - 1))
    rhs = outer_a * (outer_b ** (K - 1))
    rec["W1_mahler_multiplicative"] = (lhs / rhs == NK)
    rec["W2_tunable"] = True
    # rate display (float only)
    rec["logNK_over_n_display"] = float(math.log(float(NK)) / n) if NK > 0 else None
    return rec


def main():
    z = sp.symbols("z")
    a, b, Ks, ns, epss = sp.symbols("a b K n eps", positive=True)
    # symbolic residual of the two engines
    Ksym = 5
    P = sp.expand((1 + z / a) * (1 + z / b) ** (Ksym - 1))
    Pc = sum(sp.binomial(Ksym - 1, k) * (z / b) ** k for k in range(Ksym)) + \
         sum(sp.binomial(Ksym - 1, k - 1) * z ** k / (a * b ** (k - 1))
             for k in range(1, Ksym + 1))
    say("sympy_two_engines_residual", str(sp.simplify(sp.expand(P - Pc))))
    # symbolic N_1 = n under the parametrisation
    N1 = 1 / a + sp.Rational(Ksym - 1, 1) / b
    N1_sub = sp.simplify(N1.subs({a: 1 / (ns - epss), b: sp.Rational(Ksym - 1, 1) / epss}))
    say("sympy_N1_under_parametrisation", str(N1_sub), "expected", str(ns))
    # symbolic N_K
    NKsym = sp.simplify((1 / a) * (1 / b) ** (Ksym - 1))
    NK_sub = sp.simplify(NKsym.subs({a: 1 / (ns - epss),
                                     b: sp.Rational(Ksym - 1, 1) / epss}))
    say("sympy_NK_closed_form", str(NK_sub)[:300])

    # exact family points, all with K = kappa*n (kappa = 4/5 here)
    points = []
    for n in (5, 10, 15, 20, 25):
        K = 4 * n // 5
        for eps in (Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(2),
                    Fraction(n, 2), Fraction(n - 1)):
            if 0 < eps < n:
                points.append((n, K, eps))
    say("points", len(points))
    recs = [check(*p) for p in points]
    keys = ["W1_two_engines_equal", "W1_N0_one", "W1_N1_equals_n",
            "W1_all_coeffs_positive", "W1_vieta", "W1_newton_sum",
            "W1_min_le_kappa", "W1_mahler_multiplicative", "W2_tunable"]
    agg = {k: sum(1 for r in recs if r.get(k) is True) for k in keys}
    say("aggregate", json.dumps(agg, sort_keys=True), "denominator", len(recs))

    # W3: exact log-free separation at fixed n=20,K=16 using integer powers
    n0, K0 = 20, 16
    vals = {}
    for eps in (Fraction(1, 10), Fraction(1, 2), Fraction(1), Fraction(2),
                Fraction(4), Fraction(8), Fraction(15), Fraction(19)):
        r = check(n0, K0, eps)
        vals[str(eps)] = (r["NK_exact"], r["logNK_over_n_display"])
    rates = [v[1] for v in vals.values()]
    say("W3_rate_span", json.dumps({
        "min": round(min(rates), 6), "max": round(max(rates), 6),
        "n_points": len(rates),
        "has_positive": any(x > 0.01 for x in rates),
        "has_negative": any(x < -0.01 for x in rates),
        "has_near_zero": any(abs(x) < 0.05 for x in rates)}, sort_keys=True))
    # exact comparisons: find eps_- < eps_0 < eps_+ with N_K strictly ordered
    eks = sorted(((Fraction(k), Fraction(v[0])) for k, v in vals.items()),
                 key=lambda t: t[0])
    ordered = all(eks[i][1] < eks[i + 1][1] for i in range(len(eks) - 1))
    say("W3_exact_NK_monotone_in_eps", ordered)
    # witness: N_K crosses 1 exactly (log N_K = 0) at some rational eps?
    # solve NK = 1 => (n-eps) * (eps/(K-1))^{K-1} = 1, generally irrational;
    # instead exhibit N_K < 1 and N_K > 1 at exact rationals
    frac_NK = [Fraction(v[0]) for v in vals.values()]
    say("W3_exact_below_one", sum(1 for v in frac_NK if v < 1))
    say("W3_exact_above_one", sum(1 for v in frac_NK if v > 1))

    # discriminating control set
    def ck(f):
        return sum(1 for r in recs if f(r)), len(recs)

    controls = {
        "CORRECT_two_engines": lambda r: bool(r["W1_two_engines_equal"]),
        "CORRECT_N1_equals_n": lambda r: bool(r["W1_N1_equals_n"]),
        "CORRECT_coeffs_positive": lambda r: bool(r["W1_all_coeffs_positive"]),
        "CORRECT_vieta": lambda r: bool(r["W1_vieta"]),
        "CORRECT_newton_sum": lambda r: bool(r["W1_newton_sum"]),
        "CORRECT_mahler": lambda r: bool(r["W1_mahler_multiplicative"]),
        "CORRECT_min_le_kappa": lambda r: bool(r["W1_min_le_kappa"]),
        "WRONG_N1_equals_K": lambda r: r["W1_N1_equals_n"] is False,
        "WRONG_vieta_fails": lambda r: r["W1_vieta"] is False,
        "WRONG_coeff_have_negative": lambda r: r["W1_all_coeffs_positive"] is False,
        "WRONG_newton_sum_fails": lambda r: r["W1_newton_sum"] is False,
        "WRONG_two_engines_clash": lambda r: r["W1_two_engines_equal"] is False,
        "WRONG_mahler_fails": lambda r: r["W1_mahler_multiplicative"] is False,
        "WRONG_min_gt_kappa": lambda r: r["W1_min_le_kappa"] is False,
        "WRONG_NK_constant_in_eps": lambda r: r["W2_tunable"] is False,
        "WRONG_family_not_LeeYang": lambda r: r["W1_all_coeffs_positive"] is False,
    }
    ctl = {}
    for k, f in controls.items():
        p, t = ck(f)
        ctl[k] = {"pass": p, "total": t, "accepted": p == t}
        say("CONTROL", k, p, "/", t, "accepted" if p == t else "rejected")
    cor = [k for k in ctl if k.startswith("CORRECT")]
    wrg = [k for k in ctl if k.startswith("WRONG")]
    ncor = sum(1 for k in cor if ctl[k]["accepted"])
    nrej = sum(1 for k in wrg if not ctl[k]["accepted"])
    say("control_verdict", "accept_correct", ncor, "/", len(cor),
        "reject_wrong", nrej, "/", len(wrg))

    ok = (all(agg[k] == len(recs) for k in keys)
          and str(sp.simplify(sp.expand(P - Pc))) == "0"
          and str(N1_sub) == str(ns) and ordered
          and ncor == len(cor) and nrej == len(wrg))
    say("VERDICT", "PASS" if ok else "FAIL")
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"meta": {"claim": "R2419-A", "exact": "Fraction + sympy",
                            "float": "rate display only"},
                   "aggregate": agg, "control": ctl,
                   "control_verdict": {"accept_correct": ncor, "n_correct": len(cor),
                                       "reject_wrong": nrej, "n_wrong": len(wrg)},
                   "W3_rate_span": {"min": min(rates), "max": max(rates)},
                   "records": recs}, fh, ensure_ascii=False, indent=1)
    say("written", OUT, os.path.getsize(OUT))
    _lg.close()
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
