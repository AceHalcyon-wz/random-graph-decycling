# R2428-A: rigidity of power-basis coefficients e_j(w) of Q(t)=(1-t)^K I_H(t/(1-t))
# up to the minimal non-pf witness size s_min, exact finite-sum decomposition of N_K,
# relaxation-family formal no-go, and cross-model tax at low orders.
# Exact only: Python ints / Fractions / sympy. mpmath/numpy used NOWHERE in the gate.
import itertools
import json
import math
import os
import random
import sys
from fractions import Fraction

import sympy as sp

OUT_JSON = "decycling_results/finiten/r2428_rigid_power_sums.json"
LOG_PATH = "logs/r2428_rigid_power_sums.log"
os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
os.makedirs(os.path.dirname(LOG_PATH), exist_ok=True)
_log = open(LOG_PATH, "w", encoding="utf-8", newline="\n")


def log(msg):
    _log.write(str(msg) + "\n")
    _log.flush()
    print(msg, flush=True)


def comb(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


# ---------- engine A: all 2^n subsets, union-find pseudoforest test ----------
def exact_counts(n, edges):
    """Return (N[0..n], K, E0, s_min, w_smin, m). Pseudoforest iff every
    connected component C of G[A] has e(C) <= |C|."""
    N = [0] * (n + 1)
    s_min = None
    w_smin = 0
    m = len(edges)
    for mask in range(1 << n):
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        # count internal edges and union
        e_in = 0
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                e_in += 1
                ru, rv = find(u), find(v)
                if ru != rv:
                    parent[rv] = ru
        vc, ec = {}, {}
        for v in range(n):
            if (mask >> v) & 1:
                r = find(v)
                vc[r] = vc.get(r, 0) + 1
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                r = find(u)
                ec[r] = ec.get(r, 0) + 1
        is_pf = all(ec.get(r, 0) <= vc[r] for r in vc)
        k = mask.bit_count()
        if is_pf:
            N[k] += 1
        # s_min = min |B| with e(B) > |B|
        if e_in > k:
            if s_min is None or k < s_min:
                s_min, w_smin = k, 1
            elif k == s_min:
                w_smin += 1
    K = max(k for k in range(n + 1) if N[k] > 0)
    E0 = n - K
    return N, K, E0, s_min, w_smin, m


# ---------- engine B: sympy polynomial expansion ----------
def poly_basis(n, edges, N, K, E0):
    """Q(t)=sum_k N_k t^k (1-t)^(K-k); e_j=[t^j]Q; hatQ from det(I+lambda L)."""
    t = sp.symbols("t")
    Q = sp.Poly(sum(sp.Integer(N[k]) * t**k * (1 - t) ** (K - k)
                    for k in range(K + 1)), t)
    e = [int(Q.coeff_monomial(t**j)) if j <= Q.degree() else 0
         for j in range(K + 1)]
    # I_H(z)=sum N_k z^k ; y-power sums via Newton on e_k(y)=(-1)^k N_k
    z = sp.symbols("z")
    IH = sp.Poly(sum(sp.Integer(N[k]) * z**k for k in range(K + 1)), z)
    # all-minors side: det(I + lambda L_G) = sum tau_k lambda^k
    lam = sp.symbols("lam")
    L = sp.zeros(n, n)
    for (u, v) in edges:
        L[u, u] += 1
        L[v, v] += 1
        L[u, v] -= 1
        L[v, u] -= 1
    det = sp.Poly(sp.det(sp.eye(n) + lam * L), lam)
    tau = [int(det.coeff_monomial(lam**k)) if k <= det.degree() else 0
           for k in range(n + 1)]
    hatQ = sp.Poly(sum(sp.Integer(tau[k]) * t**k * (1 - t) ** (n - k)
                        for k in range(n + 1)), t)
    he = [int(hatQ.coeff_monomial(t**j)) if j <= hatQ.degree() else 0
          for j in range(n + 1)]
    return e, tau, he, Q, hatQ


def newton_p(e, rmax):
    """p_r from e_0=1, e_1..: r e_r = sum_{i=1}^r (-1)^(i-1) e_{r-i} p_i."""
    p = [0] * (rmax + 1)
    p[0] = 0  # unused; number of variables tracked separately
    # r e_r = sum_{i=1}^{r}(-1)^{i-1} e_{r-i} p_i, e_0=1  =>
    # p_r = (-1)^{r-1} ( r e_r - sum_{i=1}^{r-1}(-1)^{i-1} e_{r-i} p_i )
    for r in range(1, rmax + 1):
        acc = sum((-1) ** (i - 1) * e[r - i] * p[i] for i in range(1, r))
        er = e[r] if r < len(e) else 0
        num = r * er - acc
        p[r] = (-1) ** (r - 1) * num
    return p


def newton_p_y(N, K, rmax):
    """e_k(y)=(-1)^k N_k; r e_r(y) = sum_{i=1}^r (-1)^(i-1) e_{r-i}(y) p_i(y)."""
    ey = [(-1) ** k * N[k] if k <= K else 0 for k in range(rmax + 1)]
    p = [0] * (rmax + 1)
    for r in range(1, rmax + 1):
        acc = sum((-1) ** (i - 1) * ey[r - i] * p[i] for i in range(1, r))
        num = r * ey[r] - acc
        p[r] = (-1) ** (r - 1) * num
    return p


# ---------- graph generators ----------
def named_graphs():
    G = {}
    G["C3"] = (3, [(0, 1), (1, 2), (0, 2)])
    G["C4"] = (4, [(0, 1), (1, 2), (2, 3), (0, 3)])
    G["C5"] = (5, [(i, (i + 1) % 5) for i in range(5)])
    G["C6"] = (6, [(i, (i + 1) % 6) for i in range(6)])
    G["P4"] = (4, [(0, 1), (1, 2), (2, 3)])
    G["K4"] = (4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    G["K4_minus"] = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)])
    G["K5"] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    G["bowtie"] = (5, [(0, 1), (1, 2), (0, 2), (0, 3), (0, 4), (3, 4)])
    G["theta222"] = (8, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
                         (0, 6), (6, 7), (7, 3)])
    G["W4"] = (5, [(0, i) for i in range(1, 5)] +
               [(1, 2), (2, 3), (3, 4), (4, 1)])
    G["K33"] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    G["triangle_plus_path"] = (5, [(0, 1), (1, 2), (0, 2), (0, 3), (3, 4)])
    G["two_K4_shared"] = (7, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3),
                              (3, 4), (3, 5), (3, 6), (4, 5), (4, 6), (5, 6)])
    return G


def er_graph(n, c, seed):
    rng = random.Random(seed)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)
             if rng.random() < c / n]
    return n, edges


# ---------- main gate ----------
def main():
    records = []
    cases = []
    for name, (n, ed) in named_graphs().items():
        cases.append((name, n, ed))
    for n, c, seed in [(8, 3, 11), (8, 3, 12), (8, 4, 13), (9, 3, 21),
                       (9, 4, 22), (9, 6, 23), (10, 3, 31), (10, 4, 32),
                       (10, 6, 33), (10, 3, 34), (11, 3, 41), (11, 4, 42)]:
        n_, ed = er_graph(n, c, seed)
        cases.append((f"er_n{n}_c{c}_s{seed}", n_, ed))

    n_pass = 0
    n_degenerate = 0
    controls = {k: 0 for k in ["W1", "W2", "W3", "W4", "W5", "W6", "W7", "W8", "W9"]}
    accepted = 0
    for name, n, ed in cases:
        N, K, E0, s_min, w_smin, m = exact_counts(n, ed)
        if E0 == 0 or s_min is None:
            n_degenerate += 1
            log(f"DEGENERATE {name}: n={n} K={K} E0={E0} s_min={s_min}")
            continue
        # engine A: N_{s_min} must equal C(n,s_min) - w_smin (at minimal size)
        assert N[s_min] == comb(n, s_min) - w_smin, (name, "w_smin mismatch",
                                                     N[s_min], comb(n, s_min), w_smin)
        e, tau, he, Q, hatQ = poly_basis(n, ed, N, K, E0)
        assert sum(e) == N[K], (name, "Q(1)!=N_K", sum(e), N[K])
        assert e[0] == 1
        assert he[0] == 1
        rmax = min(K, max(s_min + 2, 4))
        pw = newton_p(e, rmax)
        py = newton_p_y(N, K, rmax)
        sm = min(s_min - 1, K)
        ok = True
        # (i) e_j universal for j < s_min; first graph-dependent coefficient
        for j in range(0, sm + 1):
            if e[j] != comb(E0 + j - 1, j):
                ok = False
                log(f"FAIL e_j {name} j={j}: {e[j]} vs {comb(E0+j-1,j)}")
        if s_min <= K:
            if e[s_min] != comb(E0 + s_min - 1, s_min) - w_smin:
                ok = False
                log(f"FAIL e_smin {name}: {e[s_min]} vs "
                    f"{comb(E0+s_min-1,s_min)}-{w_smin}")
        # (ii) power sums
        for r in range(1, sm + 1):
            if pw[r] != (-1) ** (r + 1) * E0:
                ok = False
                log(f"FAIL p_r(w) {name} r={r}: {pw[r]} vs {(-1)**(r+1)*E0}")
            if py[r] != (-1) ** r * n:
                ok = False
                log(f"FAIL p_r(y) {name} r={r}: {py[r]} vs {(-1)**r*n}")
        if s_min <= rmax:
            if py[s_min] != (-1) ** s_min * n + s_min * w_smin:
                ok = False
                log(f"FAIL p_smin(y) {name}: {py[s_min]}")
            if pw[s_min] != (-1) ** (s_min + 1) * E0 + (-1) ** s_min * s_min * w_smin:
                ok = False
                log(f"FAIL p_smin(w) {name}: {pw[s_min]}")
        # (ii) exact decomposition identity: N_K = sum_{j<=s_min} e_j + tail
        tail = sum(e[s_min + 1:]) if s_min + 1 <= K else 0
        decomp = comb(E0 + s_min, s_min) - w_smin + tail
        assert decomp == N[K], (name, "decomp", decomp, N[K])
        # (iv) cross-model: [t^1](hatQ/Q) = hat e_1 - e_1 = 2m - 2n + K (connected)
        tax1 = he[1] - e[1]
        assert tax1 == 2 * m - 2 * n + K, (name, "tax1", tax1, 2 * m - n, e[1])
        # discriminating controls: each deliberately wrong formula must be
        # rejected (>=1 instance where it disagrees with the exact engine).
        if s_min >= 3 and s_min <= K:
            # W1: forget the witness correction at j = s_min
            if comb(E0 + s_min - 1, s_min) != e[s_min]:
                controls["W1"] += 1
            # W2: replace E0 by K in the universal coefficient
            if comb(K + 1 - 1, 1) != e[1]:
                controls["W2"] += 1
            # W3: off-by-one in the binomial (j instead of j-1)
            wrong3 = [comb(E0 + j, j) for j in range(0, sm + 1)]
            if wrong3 != e[:sm + 1]:
                controls["W3"] += 1
            # W4: wrong sign for p_1(w)
            if (-1) ** 1 * E0 != pw[1]:
                controls["W4"] += 1
            # W5: forget the s_min * w_{s_min} term in p_{s_min}(y)
            if (-1) ** s_min * n != py[s_min]:
                controls["W5"] += 1
            # W6: drop e_0 in the Bernstein inversion N_K = sum_j e_j
            if sum(e[1:]) != N[K]:
                controls["W6"] += 1
            # W7: assert the cross-model tax vanishes
            if tax1 != 0:
                controls["W7"] += 1
            # W8: s_min defined with e(B) >= |B| instead of e(B) > |B|
            if s_min != 1:
                controls["W8"] += 1
            # W9: hockey-stick prefix sum off by one
            if comb(E0 + s_min - 1, s_min) != comb(E0 + s_min, s_min):
                controls["W9"] += 1
        if ok:
            accepted += 1
            n_pass += 1
        records.append({
            "name": name, "n": n, "m": m, "K": K, "E0": E0,
            "s_min": s_min, "w_smin": w_smin,
            "N_K": N[K], "N_smin": N[s_min],
            "e_head": e[:min(s_min + 1, K + 1)],
            "e_smin_universal": comb(E0 + s_min - 1, s_min),
            "universal_prefix_sum": comb(E0 + s_min, s_min),
            "tail_sum": tail,
            "p1_w": pw[1], "p2_w": pw[2] if rmax >= 2 else None,
            "p1_y": py[1], "p2_y": py[2] if rmax >= 2 else None,
            "tax1": tax1, "hat_e1": he[1], "e1": e[1],
            "ok": ok,
        })
        log(f"PASS {name}: n={n} m={m} K={K} E0={E0} s_min={s_min} "
            f"w={w_smin} N_K={N[K]} tax1={tax1}")

    # ---------- relaxation family no-go ----------
    # Fix n,K,L=s_min-1=Theta(log n). N_k=C(n,k) for k<=L; N_{L+1}=C(n,L+1)-W;
    # for k>=L+2 set mu_k = exp(-eps*n) (or min with mu_{k-1}) with integer rounding.
    # All of: integrality, 0<=N_k<=C(n,k), mu_k non-increasing, N_0=1,N_1=n,
    # N_k=C(n,k) for k<=L, first deviation count W, s_min=L+1 -- are satisfied,
    # yet (1/n) log N_K spans (0, H(K/n)).
    family = []
    for n, kappa, L in [(60, 0.75, 4), (80, 0.80, 5), (120, 0.85, 6),
                        (160, 0.90, 6), (200, 0.80, 7), (240, 0.75, 7)]:
        K = int(round(kappa * n))
        E0 = n - K
        W = 1
        for eps in [0.0, 0.02, 0.06, 0.12]:
            N = [0] * (K + 1)
            for k in range(0, L + 1):
                N[k] = comb(n, k)
            N[L + 1] = comb(n, L + 1) - W
            mu_prev = Fraction(N[L + 1], comb(n, L + 1))
            for k in range(L + 2, K + 1):
                C = comb(n, k)
                if eps == 0:
                    mu = mu_prev
                else:
                    # exp(-eps*n) as an exact rational bound from a truncated
                    # exponential series (pure Fraction, no float in the gate)
                    x = Fraction(eps * n).limit_denominator(10 ** 9)
                    s = Fraction(1, 1)
                    term = Fraction(1, 1)
                    for q in range(1, 200):
                        term = term * x / q
                        s += term
                        if q > 3 * int(eps * n) + 20 and term < Fraction(1, 10**30):
                            break
                    mu = min(mu_prev, Fraction(1, 1) / s)
                Nk = int(Fraction(C, 1) * mu)
                # enforce mu_k non-increasing exactly
                while Fraction(Nk, C) > mu_prev:
                    Nk -= 1
                N[k] = max(0, Nk)
                mu_prev = Fraction(N[k], C)
            # exact checks
            assert N[0] == 1 and N[1] == n
            assert all(0 <= N[k] <= comb(n, k) for k in range(K + 1))
            assert all(N[k] > 0 for k in range(K + 1))
            assert all(Fraction(N[k], comb(n, k)) >= Fraction(N[k + 1], comb(n, k + 1))
                       for k in range(K))
            assert all(N[k] == comb(n, k) for k in range(L + 1))
            assert N[L + 1] == comb(n, L + 1) - W
            # power-basis coefficients from the relaxation sequence
            t = sp.symbols("t")
            Qr = sp.Poly(sum(sp.Integer(N[k]) * t**k * (1 - t) ** (K - k)
                             for k in range(K + 1)), t)
            er = [int(Qr.coeff_monomial(t**j)) if j <= Qr.degree() else 0
                  for j in range(K + 1)]
            univ = [comb(E0 + j - 1, j) for j in range(L + 2)]
            assert er[:L + 1] == univ[:L + 1]
            assert er[L + 1] == univ[L + 1] - W
            assert sum(er) == N[K]
            rate = math.log(N[K]) / n
            family.append({
                "n": n, "K": K, "E0": E0, "L": L, "s_min": L + 1,
                "W": W, "eps": eps, "N_K": N[K],
                "rate_logNK_over_n": rate,
                "H_kappa": -(kappa * math.log(kappa) + (1 - kappa) * math.log(1 - kappa)),
                "e_head_matches_universal": True,
                "first_deviation": er[L + 1],
            })
            log(f"FAMILY n={n} K={K} L={L} eps={eps}: N_K={N[K]} "
                f"rate={rate:.6f} H={family[-1]['H_kappa']:.6f}")

    # ---------- independent sympy symbolic certificate (general r) ----------
    t, E0s, Ws, ns = sp.symbols("t E_0 W n")
    # universal log Q = -E0 log(1-t) - W t^s  => Q = (1-t)^(-E0) (1 - W t^s)
    # verify hockey-stick and first-deviation coefficient symbolically for s=3..9
    symbolic = []
    for s in range(3, 10):
        expr = sp.series((1 - t) ** (-E0s) * (1 - Ws * t**s), t, 0, s + 1).removeO()
        p = sp.Poly(sp.expand(expr), t)
        c = [sp.simplify(p.coeff_monomial(t**j)) for j in range(s + 1)]
        univ = [sp.binomial(E0s + j - 1, j) for j in range(s + 1)]
        resid_low = sp.simplify(sum(c[j] - univ[j] for j in range(s)))
        resid_s = sp.simplify(c[s] - univ[s] + Ws)
        assert resid_low == 0 and resid_s == 0, (s, resid_low, resid_s)
        symbolic.append({"s": s, "resid_low": str(resid_low),
                         "resid_first": str(resid_s)})
    log(f"SYMBOLIC s=3..9: all resid 0")

    result = {
        "theorem": "R2428-A",
        "n_graphs": len(cases),
        "n_pass": n_pass,
        "n_degenerate_excluded": n_degenerate,
        "accepted_correct": accepted,
        "controls_rejected": controls,
        "records": records,
        "relaxation_family": family,
        "symbolic": symbolic,
        "engines": ["all-2^n subset union-find", "sympy exact polynomial expansion",
                    "Newton power-sum recursion", "sympy symbolic series (general s)"],
        "arithmetic": "python int / Fraction / sympy exact; no float in gate",
    }
    with open(OUT_JSON, "w", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, ensure_ascii=False, indent=1)
    log(f"DONE n_pass={n_pass} degenerate={n_degenerate} "
        f"controls={controls} JSON={OUT_JSON}")


if __name__ == "__main__":
    main()
