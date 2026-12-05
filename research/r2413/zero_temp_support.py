# -*- coding: utf-8 -*-
"""R2413-A. Zero-temperature support localisation of the (L) target.

Reads the R2412-A exact-integer certificate (1130 finite simple graphs) and
proves, with independent Fraction/integer engines plus sympy, that the (L)
target N_K depends ONLY on the HIGH-order Mobius partial sums C_j with
j >= E_0-1 = (1-kappa)n - 1, never on the low-order negative excursion at
j_0 = s_min located by R2411-A.

Claims:
  B1  reflection weight identity (exact, pure combinatorial, all n,K,j):
      pi_j - pi_{j+1} = C(n-1-j, E_0-1)/C(n,E_0),  pi_j = C(n-j,K-j)/C(n,K).
      So the Abel weight of R2410-A IS the zero-temperature binomial kernel.
  B2  two-kernel identity (exact): N_K = sum_j C_j C(n-1-j,E_0-1)
                                      = (-1)^{E_0+1} sum_j C_j C(j,E_0-1).
  B3  antisymmetric moment constraint (exact):
      sum_j C_j [ C(n-1-j,E_0-1) - (-1)^{E_0+1} C(j,E_0-1) ] = 0.
  B4  support localisation (exact): C(j,E_0-1) = 0 for j < E_0-1, hence
      N_K = (-1)^{E_0+1} sum_{j=E_0-1}^{n-1} C_j C(j,E_0-1)  (exactly K+1 terms).
      Therefore (L) <=> that SINGLE high-order binomial moment is e^{o(n)}.
      The R2411-A low-order excursion j_0 = s_min = O(log n) carries ZERO
      information about (L) in the zero-temperature coordinate.
  B5  parity dichotomy (unconditional finite-graph theorem): if E_0 is even
      then there exists j with C_j < 0; no assumption on (L). If E_0 is odd,
      both kernels are nonnegative and N_K is the common value of two explicit
      positive sums of e^{Theta(n)}-size kernels, so (L) requires exact
      cancellation of exponential mass.
  B6  cancellation exponent: gamma_n = (1/n) log (sum_{j>=E_0-1} |C_j| C(j,E_0-1) / N_K).
      (L) forces gamma_n = Theta(1); compared with R2351-A >= log c and
      R2392-A(iii) gamma_alg = log c + o(1).
  B7  triviality check: B1-B4 are algebraic rearrangements of R2412-A(i) plus
      Pascal/Abel; the increment is B4's coordinate refutation of the R2411-A
      low-order target, B5's parity theorem and B6's rate-level exponent.

Gates: discriminating control set (accept >=5 correct, reject >=9 wrong),
sympy symbolic Pascal identity, exact Fraction, independent second engine
(recompute C_j from c_j by a separate path), degenerate-class hunter.
Floating point only in log-sum-exp rate display, never in a gate.
"""
import io, json, os, math, sys
from fractions import Fraction
from math import comb
import sympy as sp

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
SRC = os.path.join(ROOT, "decycling_results", "finiten", "r2412_zero_temp_mobius_full.json")
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2413_zero_temp_support_full.json")
LOG = os.path.join(ROOT, "logs", "r2413_zero_temp_support_full.log")
_lg = io.open(LOG, "w", encoding="utf-8", newline="\n")


def say(*a):
    s = " ".join(str(x) for x in a)
    _lg.write(s + "\n")
    _lg.flush()
    print(s, flush=True)


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def pi(n, K, j):
    return Fraction(C(n - j, K - j), C(n, K)) if 0 <= K - j <= n - j else Fraction(0)


def check(rec):
    n, K, E0 = rec["n"], rec["K"], rec["r"]
    N, c, Cj = rec["N"], rec["c"], rec["C"]
    NK = rec["N_K"]
    o = {"name": rec["name"], "n": n, "K": K, "E0": E0, "N_K": NK,
         "degenerate": rec["degenerate"], "r2": rec["r"], "C": Cj}
    # independent engine: rebuild C from c by a separate accumulation
    C2 = []
    acc = 0
    for v in c:
        acc += v
        C2.append(acc)
    o["C_independent_ok"] = (C2 == Cj and Cj[-1] == 0)
    # B1 reflection weight, exact over j=0..K
    b1 = True
    for j in range(0, K + 1):
        if pi(n, K, j) - pi(n, K, j + 1) != Fraction(C(n - 1 - j, E0 - 1), C(n, E0)):
            b1 = False
            break
    o["B1_reflection_ok"] = b1 and C(n, E0) == C(n, K)
    # B2 two kernels, exact
    aker = [C(n - 1 - j, E0 - 1) for j in range(n + 1)]
    bker = [C(j, E0 - 1) for j in range(n + 1)]
    sA = sum(Cj[j] * aker[j] for j in range(n + 1))
    sB = sum(Cj[j] * bker[j] for j in range(n + 1))
    o["B2_abel_ok"] = (sA == NK)
    o["B2_zerotemp_ok"] = ((-1) ** (E0 + 1) * sB == NK) if E0 >= 1 else None
    o["B2_two_kernel_equal"] = (sA == ((-1) ** (E0 + 1) * sB)) if E0 >= 1 else None
    # B3 antisymmetric moment
    o["B3_antisym_ok"] = (sum(Cj[j] * (aker[j] - (-1) ** (E0 + 1) * bker[j])
                              for j in range(n + 1)) == 0) if E0 >= 1 else None
    # B4 support localisation
    o["B4_low_zero"] = all(bker[j] == 0 for j in range(0, max(0, E0 - 1)))
    lo = max(0, E0 - 1)
    sHigh = sum(Cj[j] * bker[j] for j in range(lo, n + 1))
    o["B4_high_only_ok"] = ((-1) ** (E0 + 1) * sHigh == NK) if E0 >= 1 else None
    o["B4_n_terms"] = n - lo + 1
    o["B4_cut"] = lo
    # B4b exact moment hierarchy: all binomial moments of C_j of order
    # r = 0..E_0-2 vanish identically; order E_0-1 is the first nonzero one.
    if E0 >= 1:
        mom = [sum(Cj[j] * C(j, r) for j in range(n + 1)) for r in range(0, E0)]
        o["B4b_vanishing_moments_ok"] = all(v == 0 for v in mom[:-1])
        o["B4b_first_nonzero"] = (mom[E0 - 1] == (-1) ** (E0 + 1) * NK) if E0 >= 1 else None
        o["B4b_n_exact_constraints"] = max(0, E0 - 1)
    else:
        o["B4b_vanishing_moments_ok"] = None
        o["B4b_first_nonzero"] = None
        o["B4b_n_exact_constraints"] = 0
    # B5 parity dichotomy
    allnonneg = all(v >= 0 for v in Cj)
    o["B5_all_C_nonneg"] = allnonneg
    o["B5_even_implies_negative"] = (not (E0 % 2 == 0 and allnonneg)) if E0 >= 1 else None
    o["B5_parity"] = "even" if E0 % 2 == 0 else "odd"
    # B6 cancellation exponent, log-sum-exp over exact integers (display only)
    mass = sum(abs(Cj[j]) * bker[j] for j in range(lo, n + 1))
    o["B6_mass"] = mass
    if mass > 0 and NK > 0:
        o["B6_gamma"] = (math.log(mass) - math.log(NK)) / n
        o["B6_logmass_over_n"] = math.log(mass) / n
        o["B6_logNK_over_n"] = math.log(NK) / n
    else:
        o["B6_gamma"] = 0.0
        o["B6_logmass_over_n"] = 0.0
        o["B6_logNK_over_n"] = 0.0
    # magnitudes for the coordinate refutation
    o["s_min"] = rec["s_min"]
    o["j0_below_cut"] = (rec["s_min"] < lo) if rec["s_min"] <= n else None
    return o


def main():
    payload = json.load(io.open(SRC, encoding="utf-8"))
    recs = payload["records"]
    say("source", SRC, "records", len(recs))
    out = [check(x) for x in recs]
    # zero-temperature kernel is defined only for E_0 = n-K >= 1; the K=n
    # degenerate class (G itself a pseudoforest) is excluded from every gate.
    valid = [x for x in out if x["E0"] >= 1]
    nd = [x for x in valid if not x["degenerate"]]
    say("total", len(out), "valid_E0ge1", len(valid), "nondegenerate", len(nd))

    keys = ["C_independent_ok", "B1_reflection_ok", "B2_abel_ok", "B2_zerotemp_ok",
            "B2_two_kernel_equal", "B3_antisym_ok", "B4_low_zero", "B4_high_only_ok",
            "B5_even_implies_negative", "B4b_vanishing_moments_ok", "B4b_first_nonzero"]
    agg = {k: sum(1 for x in valid if x.get(k) is True) for k in keys}
    say("aggregate", json.dumps(agg, sort_keys=True), "denominator", len(valid))
    aggnd = {k: sum(1 for x in nd if x.get(k) is True) for k in keys}
    say("aggregate_nondegenerate", json.dumps(aggnd, sort_keys=True), "denominator", len(nd))

    # sympy: symbolic Pascal reflection identity and derivative formula
    Ns, Ks, js, w = sp.symbols("N K j w", integer=True, positive=True)
    E = Ns - Ks
    lhs = sp.binomial(Ns - js, Ks - js) - sp.binomial(Ns - js - 1, Ks - js - 1)
    rhs = sp.binomial(Ns - 1 - js, E - 1)
    sym_ok = sp.simplify(sp.expand_func(lhs - rhs)) == 0
    say("sympy_pascal_reflection_zero", bool(sym_ok))
    # derivative: d^E/dw^E [(1-w)^E Q(w)] at w=1 = (-1)^E E! Q(1)
    Q0 = sp.symbols("Q0")
    expr = sp.diff((1 - w) ** 4 * (Q0 + 2 * (w - 1)), w, 4).subs(w, 1)
    say("sympy_derivative_fourth", str(expr), "expected", str(sp.factorial(4) * Q0))

    # ---- discriminating control set (domain: E_0 >= 1) ----
    def frac_ok(f):
        return sum(1 for x in valid if f(x)), len(valid)

    controls = {
        "CORRECT_B1_reflection": lambda x: bool(x["B1_reflection_ok"]),
        "CORRECT_B2_two_kernels": lambda x: bool(x["B2_abel_ok"] and x["B2_zerotemp_ok"]),
        "CORRECT_B3_antisym": lambda x: bool(x["B3_antisym_ok"]),
        "CORRECT_B4_high_only": lambda x: bool(x["B4_high_only_ok"]),
        "CORRECT_B5_parity": lambda x: bool(x["B5_even_implies_negative"]),
        "CORRECT_B6_mass_ge_NK": lambda x: x["B6_mass"] >= x["N_K"],
        "WRONG_pi_j_is_Cj_weight": lambda x: all(pi(x["n"], x["K"], j) == Fraction(C(x["n"] - 1 - j, x["E0"] - 1), C(x["n"], x["E0"])) for j in range(x["K"] + 1)),
        "WRONG_low_order_contributes": lambda x: any(C(j, x["E0"] - 1) != 0 for j in range(0, x["B4_cut"])),
        "WRONG_zerotemp_sign_flipped": lambda x: ((-1) ** x["E0"] * sum(x["C"][j] * C(j, x["E0"] - 1) for j in range(x["n"] + 1)) == x["N_K"]),
        "WRONG_no_antisym_constraint": lambda x: x["B3_antisym_ok"] is False,
        "WRONG_even_E0_all_C_nonneg_possible": lambda x: x["E0"] % 2 == 0 and x["B5_all_C_nonneg"],
        "WRONG_support_all_j": lambda x: x["B4_n_terms"] == x["n"] + 1,
        "WRONG_gamma_zero": lambda x: x["B6_mass"] > x["N_K"] and x["B6_gamma"] == 0.0,
        "WRONG_NK_from_pi_weights_only": lambda x: x["B2_abel_ok"] is False,
        "WRONG_cut_at_s_min": lambda x: x["B4_cut"] == x["s_min"],
        "WRONG_two_kernels_differ": lambda x: x["B2_two_kernel_equal"] is False,
        "WRONG_high_kernel_is_uniform": lambda x: all(C(j, x["E0"] - 1) == 1 for j in range(x["B4_cut"], x["n"] + 1)),
    }
    ctl = {}
    for k, f in controls.items():
        p, t = frac_ok(f)
        ctl[k] = {"pass": p, "total": t, "accepted": p == t}
        say("CONTROL", k, p, "/", t, "accepted" if p == t else "rejected")
    cor = [k for k in ctl if k.startswith("CORRECT")]
    wrg = [k for k in ctl if k.startswith("WRONG")]
    ncor = sum(1 for k in cor if ctl[k]["accepted"])
    nrej = sum(1 for k in wrg if not ctl[k]["accepted"])
    say("control_verdict", "accept_correct", ncor, "/", len(cor),
        "reject_wrong", nrej, "/", len(wrg))

    # ---- parity / degeneracy report ----
    even_allnonneg = [x for x in valid if x["E0"] % 2 == 0 and x["B5_all_C_nonneg"]]
    odd_allnonneg = [x for x in valid if x["E0"] % 2 == 1 and x["B5_all_C_nonneg"]]
    say("parity_report", json.dumps({
        "even_E0_all_C_nonneg": len(even_allnonneg),
        "odd_E0_all_C_nonneg": len(odd_allnonneg),
        "even_E0_total": sum(1 for x in valid if x["E0"] % 2 == 0),
        "odd_E0_total": sum(1 for x in valid if x["E0"] % 2 == 1),
        "E0_ge1": len(valid)}, sort_keys=True))
    say("support_report", json.dumps({
        "cut_over_n_mean": round(sum(x["B4_cut"] / x["n"] for x in nd) / max(1, len(nd)), 6),
        "s_min_below_cut": sum(1 for x in nd if x["j0_below_cut"]),
        "n_terms_mean": round(sum(x["B4_n_terms"] for x in nd) / max(1, len(nd)), 3)}, sort_keys=True))
    # rate display (HEURISTIC, finite n<=8 only)
    gm = [x["B6_gamma"] for x in nd if x["B6_mass"] > x["N_K"]]
    say("gamma_display", json.dumps({
        "n_nontrivial": len(gm),
        "gamma_min": round(min(gm), 6) if gm else None,
        "gamma_mean": round(sum(gm) / len(gm), 6) if gm else None,
        "gamma_max": round(max(gm), 6) if gm else None}, sort_keys=True))

    ok = (all(agg[k] == len(valid) for k in ["C_independent_ok", "B1_reflection_ok",
                                             "B2_abel_ok", "B4_low_zero",
                                             "B2_zerotemp_ok", "B2_two_kernel_equal",
                                             "B3_antisym_ok", "B4_high_only_ok",
                                             "B5_even_implies_negative"])
          and sym_ok and str(expr) == str(sp.factorial(4) * Q0)
          and ncor == len(cor) and nrej == len(wrg)
          and len(even_allnonneg) == 0)
    say("VERDICT", "PASS" if ok else "FAIL")
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"meta": {"claim": "R2413-A", "source": SRC,
                            "exact": "Fraction/integer + sympy",
                            "float": "log-sum-exp rate display only"},
                   "aggregate": agg, "aggregate_nondegenerate": aggnd,
                   "control": ctl,
                   "control_verdict": {"accept_correct": ncor, "n_correct": len(cor),
                                       "reject_wrong": nrej, "n_wrong": len(wrg)},
                   "records": out}, fh, ensure_ascii=False, indent=1)
    say("written", OUT, os.path.getsize(OUT))
    _lg.close()
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
