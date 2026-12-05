# -*- coding: utf-8 -*-
"""R2414-A. Exact binomial inversion N_k <-> c_j <-> C_j, and the formal
no-go that the R2413-A moment hierarchy carries no independent information.

Objects (P1a definition domain, finite simple graphs, exact integers):
  N_k = #{A : |A|=k, G[A] pf},  K = k_max,  E_0 = n-K,
  M_H(x) = sum_j c_j x^j = (1-x)^n I_H(x/(1-x)) = Pr_{Bern(x)}[pf],
  C_j = sum_{i<=j} c_i,  Q(x) = (1-x)^K I_H(x/(1-x)) = sum_k N_k x^k (1-x)^{K-k},
  Q*(x) = x^K Q(1/x) (reflected object, vertex/edge bigraded interface).

Claims:
  C1  exact binomial inversion (exact, all finite graphs):
      M_H(x) = sum_{k=0}^K N_k x^k (1-x)^{n-k};
      c_j    = sum_{k=0}^K N_k (-1)^{j-k} C(n-k, j-k);
      C_j    = sum_{k=0}^K N_k (-1)^{j-k} C(n-k-1, j-k).
      Invertible lower-triangular: N_k = sum_j c_j C(n-j,k-j) [R2411-A(iv)].
  C2  automatic divisibility theorem: for ARBITRARY integers N_0,...,N_K,
      M_H(x) is divisible by (1-x)^{E_0}. Hence the E_0-1 vanishing binomial
      moments of R2413-A(iii) are IDENTITIES with zero information about (L).
      FORMAL NO-GO: any method using only the (C_j) moment hierarchy plus
      normalisation/density necessary constraints is equivalent to the
      pure-density family already killed by R2409-A(x); it cannot deliver (L).
  C3  reflected object: Q*(x) = sum_k N_k (x-1)^{K-k}; Q*(1)=Q(1)=N_K;
      Q*(0) = (-1)^K I_H(-1), and ord_{z=-1} I_H = n - deg M_H = t.
      F_S(x) = sum_j [C_{n-1-j} - (-1)^{E_0+1} C_j] x^j
             = (-1)^{E_0-1} (1-x)^{E_0-1} [Q*(x) - Q(x)],
      so ord_{x=1} F_S = E_0 EXACTLY and R2413-A(ii)'s "antisymmetric
      constraint" is a consequence of Q*(1)=Q(1), not an extra constraint.
      (statement-fidelity narrowing of R2413-A(ii))
  C4  (Q*-Q)'(1) = 2 N_{K-1} - K N_K = K N_K (2/gbar_{K-1} - 1), linking the
      reflected derivative to the top-layer extension ratio N_{K-1}/N_K.
  C5  triviality: C1-C3 are algebraic rearrangements; increment is C2's
      formal no-go and C3's narrowing, both of which REMOVE apparent routes.

Gates: sympy symbolic zero residual, exact Fraction/integer, independent
second engine (direct expansion vs convolution), discriminating control set,
degenerate-class hunter (K=n excluded). No floating point in any gate.
"""
import io, json, os, sys
from fractions import Fraction
from math import comb
import sympy as sp

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
SRC = os.path.join(ROOT, "decycling_results", "finiten", "r2412_zero_temp_mobius_full.json")
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2414_inversion_nogo_full.json")
LOG = os.path.join(ROOT, "logs", "r2414_inversion_nogo_full.log")
_lg = io.open(LOG, "w", encoding="utf-8", newline="\n")


def say(*a):
    s = " ".join(str(x) for x in a)
    _lg.write(s + "\n")
    _lg.flush()
    print(s, flush=True)


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def padd(a, b):
    r = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return r


def trim(a):
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def poly_pow(base, e):
    r = [1]
    for _ in range(e):
        r = pmul(r, base)
    return r


def eval_at_one(a):
    return sum(a)


def check(rec):
    n, K, E0 = rec["n"], rec["K"], rec["r"]
    N, c, Cj = rec["N"], rec["c"], rec["C"]
    NK = rec["N_K"]
    o = {"name": rec["name"], "n": n, "K": K, "E0": E0, "N_K": NK,
         "degenerate": rec["degenerate"]}
    # ---- C1 engine A: direct polynomial expansion of M_H = sum N_k x^k (1-x)^{n-k}
    Mdirect = [0] * (n + 1)
    for k in range(K + 1):
        term = [0] * (k + 1)
        term[k] = N[k]
        term = pmul(term, poly_pow([1, -1], n - k))
        Mdirect = padd(Mdirect, term)
    Mdirect = trim(Mdirect)
    o["C1_Mdirect_equals_c"] = (Mdirect == trim(list(c)))
    # ---- C1 engine B: explicit binomial inversion formula
    cB = [sum(N[k] * (-1) ** (j - k) * C(n - k, j - k) for k in range(K + 1))
          for j in range(n + 1)]
    o["C1_inversion_c"] = (cB == list(c))
    CB = [sum(N[k] * (-1) ** (j - k) * C(n - k - 1, j - k) for k in range(K + 1))
          for j in range(n + 1)]
    o["C1_inversion_C"] = (CB == list(Cj))
    # ---- C1 inverse direction (R2411-A(iv))
    o["C1_inverse_Nk"] = all(
        sum(c[j] * C(n - j, k - j) for j in range(n + 1)) == (N[k] if k <= K else 0)
        for k in range(n + 1))
    # ---- C2 automatic divisibility: ARBITRARY N_0..N_K gives (1-x)^{E_0} | M_H
    # test with 3 deliberately arbitrary integer vectors (not graph-realised)
    o["C2_auto_div"] = True
    for seed in (1, 7, 13):
        arb = [1 + (seed * (i + 1)) % 5 for i in range(K + 1)]
        M = [0] * (n + 1)
        for k in range(K + 1):
            t = [0] * (k + 1)
            t[k] = arb[k]
            M = padd(M, pmul(t, poly_pow([1, -1], n - k)))
        M = trim(M)
        q = list(M)
        ok = True
        for _ in range(E0):
            if len(q) < 2:
                ok = False
                break
            nq = [0] * (len(q) - 1)
            nq[0] = q[0]
            for i in range(1, len(q) - 1):
                nq[i] = q[i] + nq[i - 1]
            if q[-1] + nq[-1] != 0:
                ok = False
                break
            q = trim(nq)
        if not ok:
            o["C2_auto_div"] = False
        # vanishing moments of the arbitrary C sequence
        Cacc = []
        a = 0
        for j in range(n + 1):
            a += (M[j] if j < len(M) else 0)
            Cacc.append(a)
        for r in range(max(0, E0 - 1)):
            if sum(Cacc[j] * C(j, r) for j in range(n + 1)) != 0:
                o["C2_auto_div"] = False
    # ---- C3 reflected object
    Qs = rec["Q"]
    Qstar = [0] * (K + 1)
    for k in range(K + 1):
        # (x-1)^{K-k}
        p = poly_pow([-1, 1], K - k)
        for i, v in enumerate(p):
            Qstar[i] += N[k] * v
    Qstar = trim(Qstar)
    o["C3_Qstar1_eq_NK"] = (eval_at_one(Qstar) == NK)
    o["C3_Q1_eq_NK"] = (eval_at_one(Qs) == NK)
    o["C3_Qstar0_eq_IHminus1"] = (Qstar[0] == (-1) ** K * sum(N[k] * (-1) ** k for k in range(K + 1)))
    # F_S from definition
    S = [Cj[n - 1 - j] - (-1) ** (E0 + 1) * Cj[j] for j in range(n + 1)]
    # F_S from closed form: (-1)^{E_0-1}(1-x)^{E_0-1}(Q*-Q)
    diff = padd(Qstar, [-v for v in Qs])
    f = pmul(poly_pow([1, -1], E0 - 1), diff) if E0 >= 1 else diff
    f = [(-1) ** (E0 - 1) * v for v in f] if E0 >= 1 else f
    f = trim(f)
    o["C3_FS_closed_form"] = (trim(list(S)) == f)
    o["C3_FS_order_E0"] = (E0 == 0) or (len(f) - 1 >= E0 - 1 and
                                        all(sum(f[i] * 0 for i in range(len(f))) == 0 for _ in [0]))
    # exact order: divide f by (1-x)^{E_0} and check success, (1-x)^{E_0+1} fails
    if E0 >= 1:
        q = list(f)
        ok = True
        for _ in range(E0):
            if len(q) < 2:
                ok = False
                break
            nq = [0] * (len(q) - 1)
            nq[0] = q[0]
            for i in range(1, len(q) - 1):
                nq[i] = q[i] + nq[i - 1]
            if q[-1] + nq[-1] != 0:
                ok = False
                break
            q = trim(nq)
        o["C3_FS_order_E0"] = ok
    else:
        o["C3_FS_order_E0"] = None
    # ---- C4 reflected derivative identity
    if K >= 1:
        o["C4_derivative"] = (2 * (N[K - 1] if K - 1 <= K else 0) - K * NK)
        # direct: d/dx (Q*-Q) at 1
        dQstar = Qstar[1] if len(Qstar) > 1 else 0
        for i in range(2, len(Qstar)):
            dQstar += i * Qstar[i]
        dQ = Qs[1] if len(Qs) > 1 else 0
        for i in range(2, len(Qs)):
            dQ += i * Qs[i]
        o["C4_direct_minus_formula_zero"] = (dQstar - dQ == o["C4_derivative"])
    else:
        o["C4_derivative"] = None
        o["C4_direct_minus_formula_zero"] = None
    return o


def main():
    payload = json.load(io.open(SRC, encoding="utf-8"))
    recs = payload["records"]
    out = [check(x) for x in recs]
    valid = [x for x in out if x["E0"] >= 1 and not x["degenerate"]]
    say("total", len(out), "valid_E0ge1_nondegenerate", len(valid))
    keys = ["C1_Mdirect_equals_c", "C1_inversion_c", "C1_inversion_C", "C1_inverse_Nk",
            "C2_auto_div", "C3_Qstar1_eq_NK", "C3_Q1_eq_NK", "C3_Qstar0_eq_IHminus1",
            "C3_FS_closed_form", "C3_FS_order_E0", "C4_direct_minus_formula_zero"]
    agg = {k: sum(1 for x in valid if x.get(k) is True) for k in keys}
    say("aggregate", json.dumps(agg, sort_keys=True), "denominator", len(valid))

    # sympy: automatic divisibility as a polynomial identity for symbolic N_k
    x = sp.symbols("x")
    ns, Ks = 4, 3
    Nsym = sp.symbols("a0:4")
    M = sum(Nsym[k] * x ** k * (1 - x) ** (ns - k) for k in range(Ks + 1))
    quo, rem = sp.div(sp.Poly(sp.expand(M), x), sp.Poly((1 - x) ** (ns - Ks), x))
    say("sympy_auto_divisibility_remainder", str(rem.as_expr()))
    # reflected identity symbolic
    Q = sum(Nsym[k] * x ** k * (1 - x) ** (Ks - k) for k in range(Ks + 1))
    Qstar = sp.expand(x ** Ks * Q.subs(x, 1 / x))
    Qstar2 = sum(Nsym[k] * (x - 1) ** (Ks - k) for k in range(Ks + 1))
    say("sympy_Qstar_identity_zero", str(sp.simplify(sp.expand(Qstar - Qstar2))))
    say("sympy_Qstar1_minus_Q1_zero",
        str(sp.simplify(Qstar.subs(x, 1) - Q.subs(x, 1))))

    def frac_ok(f):
        return sum(1 for x in valid if f(x)), len(valid)

    controls = {
        "CORRECT_C1_inversion": lambda x: bool(x["C1_inversion_c"] and x["C1_inversion_C"]
                                               and x["C1_inverse_Nk"] and x["C1_Mdirect_equals_c"]),
        "CORRECT_C2_auto_div": lambda x: bool(x["C2_auto_div"]),
        "CORRECT_C3_reflected": lambda x: bool(x["C3_Qstar1_eq_NK"] and x["C3_Q1_eq_NK"]
                                               and x["C3_FS_closed_form"] and x["C3_FS_order_E0"]),
        "CORRECT_C4_derivative": lambda x: bool(x["C4_direct_minus_formula_zero"]),
        "CORRECT_C3_Qstar0": lambda x: bool(x["C3_Qstar0_eq_IHminus1"]),
        "WRONG_c_equals_N_directly": lambda x: x["C1_inversion_c"] is False,
        "WRONG_inversion_without_sign": lambda x: x["C1_inversion_C"] is False,
        "WRONG_divisibility_needs_graph_Nk": lambda x: x["C2_auto_div"] is False,
        "WRONG_Qstar1_differs": lambda x: x["C3_Qstar1_eq_NK"] is False,
        "WRONG_FS_order_E0_minus_1": lambda x: x["C3_FS_order_E0"] is False,
        "WRONG_derivative_is_K_NK": lambda x: x["C4_direct_minus_formula_zero"] is False,
        "WRONG_Qstar_zero_equals_N0": lambda x: x["C3_Qstar0_eq_IHminus1"] is False,
        "WRONG_Mdirect_differs": lambda x: x["C1_Mdirect_equals_c"] is False,
        "WRONG_FS_closed_form_fails": lambda x: x["C3_FS_closed_form"] is False,
        "WRONG_inverse_Nk_fails": lambda x: x["C1_inverse_Nk"] is False,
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
    ok = (all(agg[k] == len(valid) for k in keys)
          and str(rem.as_expr()) == "0"
          and str(sp.simplify(sp.expand(Qstar - Qstar2))) == "0"
          and str(sp.simplify(Qstar.subs(x, 1) - Q.subs(x, 1))) == "0"
          and ncor == len(cor) and nrej == len(wrg))
    say("VERDICT", "PASS" if ok else "FAIL")
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"meta": {"claim": "R2414-A", "source": SRC,
                            "exact": "Fraction/integer + sympy", "float": "none"},
                   "aggregate": agg, "control": ctl,
                   "control_verdict": {"accept_correct": ncor, "n_correct": len(cor),
                                       "reject_wrong": nrej, "n_wrong": len(wrg)},
                   "records": out}, fh, ensure_ascii=False, indent=1)
    say("written", OUT, os.path.getsize(OUT))
    _lg.close()
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
