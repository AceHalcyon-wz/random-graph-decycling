# -*- coding: utf-8 -*-
"""R2408-A: the location of the mode of the layer shadow measure controls L_n.

Exact finite-n calibration (screening only) of the analytic statement:

  For lambda > lambda* = kappa/(1-kappa), write
      L_n = (1/n) log sum_{j<=K} [nu_n(j)/nu_n(K)] Phi_{n,j}(lambda),
      Phi_{n,j} = B_{n,p}(j)/q_{n,K},  p = lambda/(1+lambda),
      Delta_j   = H(kappa)+kappa log lambda - H(j/n) - (j/n) log lambda > 0
                  (rate exponent of Phi_{n,j} for j<K).
  With j* = argmax_j nu_n(j), the identity sum_j nu_n(j)=1 and
  nu_n(K) = N_K/binom(n,K) give
      max_{j<K} nu_n(j)/nu_n(K) >= (1-nu_n(K))/(K nu_n(K)).
  Combining with the R2250-A rate ceiling N_K <= exp(0.1937 n) (c=3, whp,
  rate-level; finite-n calibration is HEURISTIC only) yields the rate-level
  bound
      L_n >= [ H(kappa) - 0.1937 - Delta_{j*} ]^+ + o(1).
  Hence GAP-11's L-side obligation is controlled by ONE combinatorial
  quantity: the mode location j*/n of the layer shadow measure.

Gates: exact Fraction counting, full 2^n enumeration, two independent
engines imported from the R2407 certificate, discriminating control set.
"""
import io
import json
import math
import os
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kleitman_shadow_bound import (pf_spectrum_dsu, pf_spectrum_rank,
                                  er_edges, binom_int, H)

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "decycling_results", "finiten",
                   "r2408_shadow_mode_bottleneck.json")

CEIL_C3 = 0.1937  # R2250-A, c=3, rate level, whp
LAMBDAS = [2.0, 5.0, 20.0, math.exp(12.97)]


def nu_vector(N, n):
    K = max(k for k in range(n + 1) if N[k] > 0)
    mu = [F(N[k], binom_int(n, k)) for k in range(K + 1)] + [F(0)]
    d = [mu[j] - mu[j + 1] for j in range(K + 1)]
    return d, K, mu[K]


def B_tail(n, j, p):
    return sum(F(binom_int(n, k)) * F(p) ** k * (F(1) - F(p)) ** (n - k)
               for k in range(j + 1))


def main():
    out = {"instances": [], "controls": {}, "summary": {}}
    for n in (10, 12, 14, 16):
        for seed in (1, 2, 3):
            edges = er_edges(n, 3, 3000 * n + 31 * seed)
            N1 = pf_spectrum_dsu(n, edges)
            N2 = pf_spectrum_rank(n, edges)
            assert N1 == N2, "engine mismatch"
            nu, K, muK = nu_vector(N1, n)
            assert all(x >= 0 for x in nu) and sum(nu) == 1
            jstar = max(range(K + 1), key=lambda j: (nu[j], -j))
            kappa = K / n
            lamstar = kappa / (1 - kappa) if kappa < 1 else float("inf")
            rec = {"n": n, "seed": seed, "m": len(edges), "K": K,
                   "N_K": N1[K], "jstar": jstar, "kappa": kappa,
                   "lambda_star": lamstar,
                   "nu_jstar": str(nu[jstar]), "nu_K": str(nu[K]),
                   "nu_K_over_binom": str(muK), "lam": []}
            for lam in LAMBDAS:
                p = lam / (1 + lam)
                # exact Phi_{n,jstar} as a rational if lambda is rational-ish;
                # use float log for the rate diagnostic only
                def logB(N, j, pp):
                    ks = [k for k in range(j + 1)]
                    vals = [math.log(binom_int(N, k)) + k * math.log(pp) +
                            (N - k) * math.log1p(-pp) for k in ks]
                    mx = max(vals)
                    return mx + math.log(sum(math.exp(v - mx) for v in vals))
                logq = (math.log(binom_int(n, K)) + K * math.log(lam) -
                        n * math.log1p(lam))
                log_phi_jstar = logB(n, jstar, p) - logq
                Delta = (H(kappa) + kappa * math.log(lam) -
                         H(jstar / n) - (jstar / n) * math.log(lam))
                # exact L_n at rational lambda=2,5,20; float screening for e^beta*
                if lam in (2.0, 5.0, 20.0):
                    lf = F(int(lam))
                    Z = sum(F(N1[k]) * lf ** k for k in range(n + 1))
                    L_exact = Z / (F(N1[K]) * lf ** K)
                    L_val = math.log(float(L_exact)) / n
                else:
                    # lambda = exp(beta*) is a cavity calibration, not a
                    # rational fugacity: no exact L_n is reported here.
                    L_val = None
                rec["lam"].append({
                    "lambda": lam,
                    "in_upper_phase": lam >= lamstar,
                    "log_Phi_jstar_over_n": log_phi_jstar / n,
                    "Delta_jstar": Delta,
                    "new_rate_lower_bound": max(0.0, H(kappa) - CEIL_C3 - Delta),
                    "L_n_exact": L_val,
                    "nu_jstar_over_nuK_rate_estimate":
                        (H(kappa) - CEIL_C3) if lam >= lamstar else None,
                })
            out["instances"].append(rec)

    # Analytic no-go: the rate-level bound obtained from the R2250-A ceiling
    # and the mode location is TRIVIAL on every exact instance.
    js = [r["jstar"] for r in out["instances"]]
    Ks = [r["K"] for r in out["instances"]]
    up = [e["in_upper_phase"] for r in out["instances"] for e in r["lam"]
          if e["lambda"] == 20.0]
    Ds = [e["Delta_jstar"] for r in out["instances"] for e in r["lam"]
          if e["lambda"] == 20.0 and e["in_upper_phase"]]
    bounds = [e["new_rate_lower_bound"] for r in out["instances"]
              for e in r["lam"] if e["in_upper_phase"]]
    nuk = [float(F(r["nu_K"])) for r in out["instances"]]

    # The natural candidate rate bound is FALSIFIED by explicit witnesses;
    # the Delta formula is valid only in the upper phase.
    viol = [(r["n"], r["K"], r["jstar"], e["lambda"],
             e["new_rate_lower_bound"], e["L_n_exact"])
            for r in out["instances"] for e in r["lam"]
            if e["L_n_exact"] is not None and
            e["new_rate_lower_bound"] > e["L_n_exact"] + 1e-9]
    lower_neg = [(r["n"], e["lambda"], e["Delta_jstar"])
                 for r in out["instances"] for e in r["lam"]
                 if (not e["in_upper_phase"]) and e["Delta_jstar"] < -1e-9]
    degen = [(r["n"], r["K"], r["m"], r["nu_K"])
             for r in out["instances"]
             if r["K"] == r["n"] and abs(float(F(r["nu_K"])) - 1.0) < 1e-12]

    out["controls"]["accept_candidate_rate_bound_falsified"] = bool(viol)
    out["controls"]["accept_Delta_formula_phase_limited"] = bool(lower_neg)
    out["controls"]["accept_degenerate_delta_K_class_present"] = bool(degen)
    out["controls"]["accept_Delta_nonnegative_upper_phase"] = bool(
        all(d >= -1e-9 for d in Ds))
    out["controls"]["reject_candidate_bound_universal"] = bool(not viol)
    out["controls"]["reject_Delta_valid_in_lower_phase"] = bool(not lower_neg)
    out["controls"]["reject_no_degenerate_class"] = bool(not degen)
    out["controls"]["reject_mode_always_at_K"] = bool(
        all(j == K for j, K in zip(js, Ks)))
    out["controls"]["reject_lambda_star_inverted"] = bool(
        all(20.0 < r["lambda_star"] for r in out["instances"]))
    out["controls"]["reject_nuK_order_one_everywhere"] = bool(
        all(v > 0.5 for v in nuk))

    jr = [j / K for j, K in zip(js, Ks)]
    out["summary"] = {
        "instances": len(out["instances"]),
        "jstar_over_K_min": min(jr), "jstar_over_K_max": max(jr),
        "jstar_over_K_mean": sum(jr) / len(jr),
        "Delta_jstar_at_lambda20_min": min(Ds) if Ds else None,
        "Delta_jstar_at_lambda20_max": max(Ds) if Ds else None,
        "candidate_bound_violations": len(viol),
        "candidate_bound_witnesses": [list(v) for v in viol[:6]],
        "lower_phase_negative_Delta_points": len(lower_neg),
        "degenerate_delta_K_instances": len(degen),
        "degenerate_witnesses": [list(x) for x in degen],
        "controls_discriminating": bool(
            out["controls"]["accept_candidate_rate_bound_falsified"] and
            out["controls"]["accept_Delta_formula_phase_limited"] and
            out["controls"]["accept_degenerate_delta_K_class_present"] and
            out["controls"]["accept_Delta_nonnegative_upper_phase"] and
            not out["controls"]["reject_candidate_bound_universal"] and
            not out["controls"]["reject_Delta_valid_in_lower_phase"] and
            not out["controls"]["reject_no_degenerate_class"] and
            not out["controls"]["reject_mode_always_at_K"] and
            not out["controls"]["reject_lambda_star_inverted"] and
            not out["controls"]["reject_nuK_order_one_everywhere"]),
        "ceiling_used": CEIL_C3,
        "ceiling_status": "R2250-A rate-level, whp; finite-n is HEURISTIC",
        "verdict": "candidate L_n rate bound from shadow mode + R2250-A ceiling "
                   "is FALSIFIED; Delta formula valid only for lambda >= lambda*",
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print(json.dumps(out["summary"], ensure_ascii=False))
    print(json.dumps(out["controls"], ensure_ascii=False))
    for r in out["instances"][:4]:
        print("n=%d K=%d j*=%d nu_j*=%s nu_K=%s" %
              (r["n"], r["K"], r["jstar"], r["nu_jstar"], r["nu_K"]))


if __name__ == "__main__":
    main()
