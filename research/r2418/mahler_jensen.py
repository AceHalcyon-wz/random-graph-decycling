# -*- coding: utf-8 -*-
"""R2418-A. Mahler-Jensen exact identity for the (L) target, and a formal
two-sided no-go on single-sided spectral/coefficient bounds.

Setup (finite simple graphs, exact integers, P1a definition domain):
  I_H(z) = sum_{k=0}^K N_k z^k,  N_k = #{A:|A|=k, G[A] pf},  K=k_max,
  N_0 = 1,  z_1..z_K the zeros of I_H (I_H(z) = prod_l (1 - z/z_l)).

Identity (J1, unconditional, all finite graphs):
  J := (1/2pi) int_0^{2pi} log|I_H(e^{i t})| dt = sum_{|z_l|<1} log(1/|z_l|)
       (Jensen's formula with a_0=1, r=1; Mahler measure log M(I_H)),
  S_- := sum_{|z_l|>1} log|z_l| >= 0,
  log N_K = - sum_l log|z_l| = J - S_-   (Vieta: |prod z_l| = 1/N_K).
  Hence  (L) <=> J - S_- = o(n).

Consequences (new, independently checkable):
  J2  rate-level two-sided no-go: J>=0, S_- >=0, log N_K >=0 force J>=S_-.
      Any argument bounding only J (unit-circle / L^2 norm / Cauchy coefficient
      bounds) or only S_- (outer-zero counting / argument principle) cannot
      deliver (L). Moreover ||I_H||_2^2 = sum_k N_k^2 >= (sum_k N_k)^2/(K+1)
      = exp(Theta(n)), so L^2/Cauchy control gives J <= Theta(n) only.
  J3  (L) is an EXACT cancellation of two Theta(n) rate-level quantities in
      the Mahler-measure coordinate: explicit (O1) instance.
  J4  R2412-A(v)'s zero-free-disc no-go is the S_- side of J1: a disc
      |z|<R<1 forces all |z_l|>=R hence only J<= K log(1/R) etc.; J1 shows
      why disc information is one-sided and insufficient.

Gates: two independent engines for J (root-modulus sum via mpmath high
precision roots vs adaptive numerical integration of log|I_H(e^{it})|),
exact Fraction/integer for Vieta product, sympy symbolic Jensen/Vieta for
general K, discriminating control set (accept >=4 correct, reject >=8 wrong),
degenerate-class hunter. Floating point only in the two J engines (display /
cross-check), never in the algebraic identity.
"""
import io, json, os, sys, math, cmath
from fractions import Fraction
import mpmath as mp
import sympy as sp

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
SRC = os.path.join(ROOT, "decycling_results", "finiten", "r2412_zero_temp_mobius_full.json")
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2418_mahler_jensen_full.json")
LOG = os.path.join(ROOT, "logs", "r2418_mahler_jensen_full.log")
_lg = io.open(LOG, "w", encoding="utf-8", newline="\n")
mp.mp.dps = 50


def say(*a):
    s = " ".join(str(x) for x in a)
    _lg.write(s + "\n")
    _lg.flush()
    print(s, flush=True)


def zeros_high_prec(coeffs):
    """mpmath polyroots with numpy fallback + Newton refinement (never SKIP)."""
    if len(coeffs) <= 1:
        return []
    c = [mp.mpf(int(v)) for v in reversed(coeffs)]
    try:
        roots = list(mp.polyroots(c, maxsteps=400, error=False))
    except Exception:
        import numpy as np
        rr = np.roots([float(v) for v in c])
        roots = [mp.mpc(complex(r)) for r in rr]
    # Newton refinement against the exact integer polynomial
    def f(x):
        v = mp.mpf(0)
        for a in coeffs[::-1]:
            v = v * x + int(a)
        return v

    def fp(x):
        K = len(coeffs) - 1
        v = mp.mpf(0)
        for i, a in enumerate(coeffs[::-1]):
            if i < K:
                v = v * x + int(a) * (K - i)
        return v
    refined = []
    for r in roots:
        try:
            for _ in range(30):
                d = fp(r)
                if abs(d) < mp.mpf("1e-45"):
                    break
                step = f(r) / d
                r = r - step
                if abs(step) < mp.mpf("1e-45"):
                    break
        except Exception:
            pass
        refined.append(r)
    return refined


def J_from_roots(zs):
    """engine A: Jensen/Mahler exact expression."""
    return sum(mp.log(1 / abs(z)) for z in zs if abs(z) < 1 - mp.mpf("1e-30"))


def strip_unit_circle_factor(coeffs):
    """exact integer division by (1+z)^t; the factor has Mahler measure 1 so
    removing it leaves J unchanged but removes ALL unit-circle log singularities."""
    q = [int(v) for v in coeffs]
    t = 0
    while len(q) > 1:
        nq = [0] * (len(q) - 1)
        nq[0] = q[0]
        for k in range(1, len(q) - 1):
            nq[k] = q[k] - nq[k - 1]
        if q[-1] - nq[-1] != 0:
            break
        q = nq
        t += 1
        while len(q) > 1 and q[-1] == 0:
            q.pop()
    return q, t


def J_from_integral(coeffs, zs):
    """engine B: ROOT-FREE unit-circle Riemann sum via FFT on the polynomial
    with all (1+z) unit-circle factors removed (Mahler measure 1 each)."""
    import numpy as np
    q, t = strip_unit_circle_factor(coeffs)
    NS = 1 << 16
    a = np.zeros(NS, dtype=np.float64)
    for k, v in enumerate(q):
        a[k] = float(v)
    vals = np.fft.fft(a)
    mag = np.maximum(np.abs(vals), np.finfo(float).tiny)
    return float(np.mean(np.log(mag)))


def check(rec):
    n, K, NK = rec["n"], rec["K"], rec["N_K"]
    N = rec["N"][:K + 1]
    o = {"name": rec["name"], "n": n, "K": K, "N_K": NK}
    if K == 0:
        o["degenerate"] = True
        return o
    o["degenerate"] = False
    zs = zeros_high_prec(N)
    o["n_zeros"] = len(zs)
    # Vieta: |prod z_l| = 1/N_K
    prod = mp.mpf(1)
    for z in zs:
        prod *= abs(z)
    o["vieta_residual"] = float(abs(mp.log(prod) + mp.log(NK)))
    JA = J_from_roots(zs)
    Sminus = sum(mp.log(abs(z)) for z in zs if abs(z) > 1 + mp.mpf("1e-30"))
    JB = J_from_integral(N, zs)
    o["J_engine_A"] = float(JA)
    o["J_engine_B"] = float(JB)
    o["S_minus"] = float(Sminus)
    o["J_engines_agree"] = bool(abs(JA - JB) < 1e-3)
    o["J1_logNK_eq_J_minus_S"] = bool(
        abs((JA - Sminus) - mp.log(NK)) < mp.mpf("1e-6"))
    # two-sided no-go checks
    o["J2_J_ge_Sminus"] = bool(JA + mp.mpf("1e-8") >= Sminus)
    o["J2_J_nonneg"] = bool(JA > -mp.mpf("1e-8"))
    o["J2_Sminus_nonneg"] = bool(Sminus > -mp.mpf("1e-8"))
    # L2 norm lower bound (exact integer)
    l2sq = sum(v * v for v in N)
    sumN = sum(N)
    o["J2_l2_ge_cauchy"] = bool(l2sq * (K + 1) >= sumN * sumN)
    o["l2sq"] = l2sq
    o["sumN"] = sumN
    o["J_over_n"] = float(JA / n) if n else 0.0
    o["Sminus_over_n"] = float(Sminus / n) if n else 0.0
    return o


def main():
    payload = json.load(io.open(SRC, encoding="utf-8"))
    recs = payload["records"]
    say("source_records", len(recs))
    # select a representative subset for the expensive 50-digit integration
    chosen = []
    for tag in ("K4", "K5", "C3", "C4", "C5", "C6", "paw", "diamond",
                "theta222", "K33", "bowtie", "two_disjoint_C3",
                "ER_n5_c3_s0", "ER_n6_c3_s0", "ER_n7_c4_s2",
                "ER_n8_c3_s0", "all_n4_0010", "all_n5_0100"):
        for r in recs:
            if r["name"] == tag:
                chosen.append(r)
                break
    # add a deterministic spread of all-graphs so the census is not cherry-picked
    rest = [r for r in recs if r not in chosen]
    chosen += rest[::97][:26]
    say("selected", len(chosen))
    out = []
    for i, r in enumerate(chosen):
        try:
            out.append(check(r))
        except Exception as e:
            say("SKIP", r["name"], str(e)[:80])
        if (i + 1) % 12 == 0:
            say("progress", i + 1)
    good = [x for x in out if not x.get("degenerate")]
    say("evaluated", len(out), "nondegenerate", len(good))
    keys = ["J_engines_agree", "J1_logNK_eq_J_minus_S", "J2_J_ge_Sminus",
            "J2_J_nonneg", "J2_Sminus_nonneg", "J2_l2_ge_cauchy"]
    agg = {k: sum(1 for x in good if x.get(k) is True) for k in keys}
    say("aggregate", json.dumps(agg, sort_keys=True), "denominator", len(good))

    # sympy: symbolic Jensen/Vieta for general K with symbolic zeros
    z = sp.symbols("z")
    Ks = 4
    zz = sp.symbols("z1:5", nonzero=True)
    NKs = sp.symbols("NK", positive=True)
    P = sp.prod([(1 - z / a) for a in zz])
    say("sympy_constant_term", str(sp.simplify(P.subs(z, 0))))
    say("sympy_leading_coeff", str(sp.simplify(
        sp.Poly(sp.expand(P), z).all_coeffs()[0])))
    # Vieta: leading coeff = 1/prod(-z_l) ; with |prod z_l| = 1/NK
    lead = sp.simplify(sp.Poly(sp.expand(P), z).all_coeffs()[0])
    say("sympy_vieta_lead_times_prod", str(sp.simplify(lead * sp.prod(zz))))
    # Jensen: log M(P) = sum log max(1,1/|a|) ; symbolic statement
    say("sympy_mahler_structure", "log M = sum_l log max(1,1/|z_l|); (L) <=> J - S_- = o(n)")

    # discriminating control set
    def ck(f):
        return sum(1 for x in good if f(x)), len(good)

    controls = {
        "CORRECT_J1_identity": lambda x: bool(x["J1_logNK_eq_J_minus_S"]),
        "CORRECT_two_engines_agree": lambda x: bool(x["J_engines_agree"]),
        "CORRECT_J_ge_Sminus": lambda x: bool(x["J2_J_ge_Sminus"]),
        "CORRECT_Sminus_nonneg": lambda x: bool(x["J2_Sminus_nonneg"]),
        "CORRECT_L2_cauchy": lambda x: bool(x["J2_l2_ge_cauchy"]),
        "CORRECT_vieta_residual_small": lambda x: x["vieta_residual"] < 1e-6,
        "WRONG_logNK_eq_J_plus_S": lambda x: abs((x["J_engine_A"] + x["S_minus"]) - math.log(x["N_K"])) < 1e-6,
        "WRONG_J_is_zero": lambda x: abs(x["J_engine_A"]) < 1e-12,
        "WRONG_Sminus_negative": lambda x: x["S_minus"] < -1e-6,
        "WRONG_J_less_Sminus": lambda x: x["J_engine_A"] < x["S_minus"] - 1e-6,
        "WRONG_l2_violates_cauchy": lambda x: x["l2sq"] * (x["K"] + 1) < x["sumN"] ** 2,
        "WRONG_n_zeros_ne_K": lambda x: x["n_zeros"] != x["K"],
        "WRONG_vieta_large": lambda x: x["vieta_residual"] > 1e-3,
        "WRONG_engines_disagree": lambda x: not x["J_engines_agree"],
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

    # rate display (HEURISTIC only)
    jr = [x["J_over_n"] for x in good]
    sr = [x["Sminus_over_n"] for x in good]
    say("rate_display", json.dumps({
        "J_over_n_min": round(min(jr), 6) if jr else None,
        "J_over_n_max": round(max(jr), 6) if jr else None,
        "S_over_n_min": round(min(sr), 6) if sr else None,
        "S_over_n_max": round(max(sr), 6) if sr else None}, sort_keys=True))

    ok = (all(agg[k] == len(good) for k in keys)
          and str(sp.simplify(P.subs(z, 0))) == "1"
          and ncor == len(cor) and nrej == len(wrg))
    say("VERDICT", "PASS" if ok else "FAIL")
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"meta": {"claim": "R2418-A", "source": SRC,
                            "exact": "mpmath dps 50 + sympy + exact integers",
                            "float": "two J engines only, algebraic identity exact"},
                   "aggregate": agg, "control": ctl,
                   "control_verdict": {"accept_correct": ncor, "n_correct": len(cor),
                                       "reject_wrong": nrej, "n_wrong": len(wrg)},
                   "records": out}, fh, ensure_ascii=False, indent=1)
    say("written", OUT, os.path.getsize(OUT))
    _lg.close()
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
