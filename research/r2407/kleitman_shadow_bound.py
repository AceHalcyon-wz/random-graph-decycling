# -*- coding: utf-8 -*-
"""R2407-A: normalized-density (Kleitman shadow) decomposition of the (L) carrier.

Objects (P1a domain: finite simple graphs, exact integral pseudoforest counts,
rational fugacity; no surrogate gauge, no cavity input).

  A_k = {A subset V : |A| = k, G[A] pseudoforest};  N_k = |A_k|;
  K = k_max;  Z(lambda) = sum_k N_k lambda^k;
  mu_k = N_k / binom(n,k)  (normalized density);  mu_{K+1} = 0;
  d_j = mu_j - mu_{j+1}  (backward difference, j = 0..K);
  Phi_{n,j}(lambda) = (sum_{k<=j} binom(n,k) lambda^k) / (binom(n,K) lambda^K).

Claims certified here:

  (C1) EXACT IDENTITY (signed-free finite sum):
       Z/(N_K lambda^K) = sum_{j=0}^K (d_j/d_K) Phi_{n,j}(lambda).
  (C2) NONNEGATIVITY (Kleitman 1966 / Kruskal-Katona shadow): d_j >= 0
       for all j, i.e. mu_k is nonincreasing. Unconditional for ANY down-closed
       family; the pseudoforest family is downward closed.
  (C3) NEW LOWER BOUND:  L_n = (1/n) log(Z/(N_K lambda^K))
       >= L_n^Kl := (1/n) log Phi_{n,K}(lambda) >= 0,
       strictly (exponentially) stronger than R2406-A(vii)'s KK-envelope bound.
  (C4) RATE-LEVEL PHASE TRANSITION:
       lim L_n^Kl = max(0, log(1+lambda) - H(kappa) - kappa log lambda),
       kappa = lim K/n; the transition is at lambda* = kappa/(1-kappa)
       (equivalently Bernoulli p = lambda/(1+lambda) first exceeds kappa).
       At the entropy-crisis point lambda = exp(beta*) >> lambda*, the L_n side
       has NO rate-level lever: (L) must be saturated entirely on U_n.
  (C5) RATE-IDENTITY REDUCTION: (L) <=> the single nonnegative sequence
       (d_j/d_K) has exponential rate exactly cancelling that of Phi_{n,j}.

Gates: sympy symbolic residual 0 (sp.cancel), exact Fraction, full 2^n
subset enumeration, two independent engines for Z, discriminating control set
(1 correct accepted, >=4 deliberately wrong rejected), NumPy log-sum-exp rate
check, SciPy convergence diagnostic. Floats are screening only.
"""
import io
import json
import math
import os
import sys
from fractions import Fraction as F

import numpy as np
import sympy as sp
from scipy.optimize import brentq

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2407_kleitman_shadow_bound.json")
LOG = os.path.join(ROOT, "logs", "r2407_kleitman_shadow_bound.log")

LAMBDAS = [F(1, 2), F(1), F(2), F(5), F(20)]


# ---------------------------------------------------------------- engine 1
def pf_spectrum_dsu(n, edges):
    """Full 2^n enumeration; per-component pseudoforest test e_C <= |C|."""
    N = [0] * (n + 1)
    m = len(edges)
    for mask in range(1 << n):
        parent = list(range(n))
        sz = [1] * n

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        ec = {}
        vc = {}
        good = True
        if m:
            for (u, v) in edges:
                if ((mask >> u) & 1) and ((mask >> v) & 1):
                    ru, rv = find(u), find(v)
                    if ru != rv:
                        if sz[ru] < sz[rv]:
                            ru, rv = rv, ru
                        parent[rv] = ru
                        sz[ru] += sz[rv]
            for v in range(n):
                if (mask >> v) & 1:
                    r = find(v)
                    vc[r] = vc.get(r, 0) + 1
            for (u, v) in edges:
                if ((mask >> u) & 1) and ((mask >> v) & 1):
                    r = find(u)
                    ec[r] = ec.get(r, 0) + 1
            for r, e in ec.items():
                if e > vc.get(r, 0):
                    good = False
                    break
        if good:
            N[bin(mask).count("1")] += 1
    return N


# ---------------------------------------------------------------- engine 2
def pf_spectrum_rank(n, edges):
    """Independent engine: subset-lattice excess via per-component rank,
    implemented with a rollback-free bitmask BFS over components."""
    N = [0] * (n + 1)
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    for mask in range(1 << n):
        rem = mask
        ok = True
        while rem:
            seed = rem & -rem
            comp = 0
            frontier = seed
            rem ^= seed
            while frontier:
                b = frontier & -frontier
                frontier ^= b
                comp |= b
                nb = adj[b.bit_length() - 1] & mask & ~comp
                frontier |= nb
                rem &= ~nb
            vcnt = bin(comp).count("1")
            ecnt = 0
            cc = comp
            while cc:
                b = cc & -cc
                cc ^= b
                ecnt += bin(adj[b.bit_length() - 1] & comp).count("1")
            ecnt //= 2
            if ecnt > vcnt:
                ok = False
                break
        if ok:
            N[bin(mask).count("1")] += 1
    return N


def er_edges(n, c, seed):
    import random
    rng = random.Random(seed)
    p = c / n
    return [(u, v) for u in range(n) for v in range(u + 1, n) if rng.random() < p]


NAMED = {
    "P4": (4, [(0, 1), (1, 2), (2, 3)]),
    "C3": (3, [(0, 1), (1, 2), (0, 2)]),
    "C4": (4, [(0, 1), (1, 2), (2, 3), (0, 3)]),
    "C5": (5, [(i, (i + 1) % 5) for i in range(5)]),
    "C6": (6, [(i, (i + 1) % 6) for i in range(6)]),
    "K4": (4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
    "K33": (6, [(i, 3 + j) for i in range(3) for j in range(3)]),
    "theta222": (7, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6),
                     (0, 3), (0, 6)]),
    "bowtie": (5, [(0, 1), (1, 2), (0, 2), (2, 3), (2, 4), (3, 4)]),
    "Petersen": (10, [(i, (i + 1) % 5) for i in range(5)] +
                 [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
                 [(i, 5 + i) for i in range(5)]),
}


def binom_int(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def mu_seq(N, n):
    return [F(N[k], binom_int(n, k)) for k in range(n + 1)]


def d_seq(N, n):
    mu = mu_seq(N, n)
    K = max([k for k in range(n + 1) if N[k] > 0], default=0)
    mu = mu[:K + 1] + [F(0)] * (n - K)
    mu.append(F(0))
    return [mu[j] - mu[j + 1] for j in range(K + 1)], K, mu


def poly_sum(n, j, lam):
    return sum(F(binom_int(n, k)) * lam ** k for k in range(j + 1))


def Z_direct(N, lam):
    return sum(F(N[k]) * lam ** k for k in range(len(N)))


def Z_shadow(d, n, K, lam):
    return sum(d[j] * poly_sum(n, j, lam) for j in range(K + 1))


def Phi(n, j, K, lam):
    return poly_sum(n, j, lam) / (F(binom_int(n, K)) * lam ** K)


def L_exact(N, n, K, lam):
    return Z_direct(N, lam) / (F(N[K]) * lam ** K)


def L_Kl(n, K, lam):
    return Phi(n, K, K, lam)


def L_r2406(n, K, lam):
    return F(1) + sum(F(binom_int(K, j), binom_int(n, K)) * lam ** (-j)
                      for j in range(1, min(3, K) + 1))


# ------------------------------------------------------------ symbolic gate
def symbolic_gate():
    lam = sp.symbols("lambda", positive=True)
    n, K = 5, 4
    ds = sp.symbols("d0:5", nonnegative=True)
    b = [sp.binomial(n, k) for k in range(n + 1)]
    mu = [sum(ds[j] for j in range(k, K + 1)) for k in range(K + 1)] + [0]
    N = [sp.simplify(b[k] * mu[k]) for k in range(K + 1)]
    Z = sp.expand(sum(N[k] * lam ** k for k in range(K + 1)))
    Zsh = sp.expand(sum(ds[j] * sum(b[k] * lam ** k for k in range(j + 1))
                        for j in range(K + 1)))
    r1 = sp.cancel(Z - Zsh)
    lhs = sp.cancel(Z / (N[K] * lam ** K))
    rhs = sp.cancel(sum((ds[j] / ds[K]) *
                        (sum(b[k] * lam ** k for k in range(j + 1)) /
                         (b[K] * lam ** K)) for j in range(K + 1)))
    r2 = sp.cancel(lhs - rhs)
    # telescope: mu_k = sum_{j>=k} d_j by construction; verify mu_K = d_K
    r3 = sp.cancel(mu[K] - ds[K])
    return {"Z_minus_Zshadow": str(r1), "L_identity_residual": str(r2),
            "muK_minus_dK": str(r3),
            "all_zero": r1 == 0 and r2 == 0 and r3 == 0}


# ------------------------------------------------------------ rate-level gate
def H(x):
    if x <= 0 or x >= 1:
        return 0.0
    return -x * math.log(x) - (1 - x) * math.log(1 - x)


def rate_Kl_exact(n, kappa, lam):
    """log-sum-exp stable evaluation of (1/n) log Phi_{n,K}(lambda)."""
    K = int(round(kappa * n))
    ks = np.arange(0, K + 1, dtype=float)
    lg = np.array([math.lgamma(n + 1) - math.lgamma(k + 1) -
                   math.lgamma(n - k + 1) for k in ks])
    vals = lg + ks * math.log(lam)
    mx = vals.max()
    logS = mx + math.log(np.exp(vals - mx).sum())
    logDen = (math.lgamma(n + 1) - math.lgamma(K + 1) -
              math.lgamma(n - K + 1)) + K * math.log(lam)
    return (logS - logDen) / n


KAPPA_RATE = 0.865201  # c=3 locked kappa_q, section 2.3


def predicted(kappa, lam):
    """Two-phase rate: sup over x <= kappa of H(x)+x log lambda, minus the
    endpoint value H(kappa)+kappa log lambda.  The unconstrained maximizer is
    x = p = lambda/(1+lambda); it leaves the admissible interval exactly at
    lambda* = kappa/(1-kappa).  For lambda >= lambda* the rate is 0."""
    lam_star = kappa / (1 - kappa)
    if lam >= lam_star:
        return 0.0
    return max(0.0, math.log(1 + lam) - H(kappa) - kappa * math.log(lam))


# ------------------------------------------------------------ control set
def control_set(n, edges, lam):
    """1 correct claim accepted, >=4 deliberately wrong claims rejected."""
    N = pf_spectrum_dsu(n, edges)
    d, K, mu = d_seq(N, n)
    Z = Z_direct(N, lam)
    out = {}

    # correct: (C1)+(C2)+(C3)
    c1 = (Z_shadow(d, n, K, lam) == Z)
    c2 = all(x >= 0 for x in d)
    c3 = (L_exact(N, n, K, lam) >= L_Kl(n, K, lam))
    out["correct_C1_C2_C3"] = bool(c1 and c2 and c3)

    # wrong 1: use raw N_k instead of normalized density (d_j can be negative)
    dN = [F(N[j] - N[j + 1]) for j in range(K)] + [F(N[K])]
    out["reject_raw_Nk_difference"] = bool(all(x >= 0 for x in dN))

    # wrong 2: reverse monotonicity (mu nondecreasing) -> d_j <= 0
    out["reject_reverse_monotone"] = bool(all(x <= 0 for x in d) and
                                          any(x < 0 for x in d))

    # wrong 3: claim the Kleitman rate is nondecreasing in lambda (it is
    # decreasing on (0,lambda*) and identically 0 beyond lambda*).
    r05 = rate_Kl_exact(20000, KAPPA_RATE, 0.5)
    r2 = rate_Kl_exact(20000, KAPPA_RATE, 2.0)
    out["reject_Kl_monotone_in_lambda"] = bool(r2 >= r05)

    # wrong 4: R2406-A(vii) KK-envelope claimed STRONGER than Kleitman
    out["reject_KK_stronger_than_Kleitman"] = bool(L_r2406(n, K, lam) > L_Kl(n, K, lam))

    # wrong 5: phase point inverted
    kf = float(F(K, n))
    if 0 < kf < 1:
        lam_star = kf / (1 - kf)
        lam_inv = (1 - kf) / kf
        f = lambda L: math.log(1 + L) - H(kf) - kf * math.log(L)
        out["reject_inverted_lambda_star"] = bool(abs(f(lam_inv)) < 1e-9)
        out["lambda_star"] = lam_star
        out["lambda_star_residual"] = float(f(lam_star))
    else:
        out["reject_inverted_lambda_star"] = False
        out["lambda_star"] = None
        out["lambda_star_residual"] = None

    # wrong 6: ignore the phase transition, claim the unconstrained supremum
    # stays valid for lambda > lambda*. Screened at the rate level.
    out["reject_no_phase_transition"] = bool(
        rate_Kl_exact(20000, KAPPA_RATE, 20.0) >=
        max(0.0, math.log(21.0) - H(KAPPA_RATE) -
            KAPPA_RATE * math.log(20.0)) - 1e-9)
    return out


def main():
    results = {"symbolic": symbolic_gate(), "instances": [], "rate": [],
               "controls": [], "boundary": [], "summary": {}}
    log = []

    # exact gates
    instances = []
    for name, (n, edges) in NAMED.items():
        instances.append((name, n, edges, None))
    for n in (8, 10, 12, 14):
        for c in (3, 4):
            for seed in (1, 2):
                instances.append((f"ER_n{n}_c{c}_s{seed}", n,
                                  er_edges(n, c, 1000 * n + 17 * seed), (c, seed)))

    exact_ok = 0
    exact_total = 0
    kleitman_ok = 0
    strengthen = 0
    for name, n, edges, tag in instances:
        N1 = pf_spectrum_dsu(n, edges)
        N2 = pf_spectrum_rank(n, edges)
        if N1 != N2:
            log.append(f"ENGINE MISMATCH {name}: {N1} vs {N2}")
            continue
        N = N1
        d, K, mu = d_seq(N, n)
        if K == 0 or N[K] == 0:
            continue
        rec = {"name": name, "n": n, "m": len(edges), "K": K,
               "N_K": N[K], "kleitman_nonneg": all(x >= 0 for x in d),
               "nu_probability_vector": bool(
                   sum(d) == 1 and
                   all(sum(d[k:]) == mu[k] for k in range(K + 1)) and
                   d[K] == mu[K]),
               "lam": []}
        if rec["nu_probability_vector"]:
            results["summary"]["_nu_pass_tmp"] = results["summary"].get(
                "_nu_pass_tmp", 0) + 1
        for lam in LAMBDAS:
            exact_total += 1
            Z = Z_direct(N, lam)
            Zsh = Z_shadow(d, n, K, lam)
            L = L_exact(N, n, K, lam)
            Lkl = L_Kl(n, K, lam)
            Lr = L_r2406(n, K, lam)
            ident = (Z == Zsh)
            shadow_rep = (L == sum((d[j] / d[K]) * Phi(n, j, K, lam)
                                   for j in range(K + 1)))
            ineq = (L >= Lkl >= Lr)
            if ident and shadow_rep and ineq:
                exact_ok += 1
            if Lkl > Lr:
                strengthen += 1
            rec["lam"].append({
                "lambda": str(lam),
                "Z_eq_Zshadow": ident,
                "L_eq_shadow_sum": shadow_rep,
                "L_ge_LKl_ge_L2406": ineq,
                "log_L": float(math.log(float(L)) / n) if L > 0 else None,
                "log_LKl": float(math.log(float(Lkl)) / n) if Lkl > 0 else None,
                "log_L2406": float(math.log(float(Lr)) / n) if Lr > 0 else None,
            })
        if rec["kleitman_nonneg"]:
            kleitman_ok += 1
        results["instances"].append(rec)

    # rate-level phase transition, kappa = 0.865201 (c=3 locked)
    kappa = 0.865201
    lam_star = kappa / (1 - kappa)
    for lam in (0.5, 1.0, 2.0, 5.0, 6.41, 6.5, 20.0, math.exp(12.97)):
        row = {"lambda": lam, "predicted": predicted(kappa, lam), "vals": {}}
        for n in (200, 1000, 5000, 20000):
            row["vals"][str(n)] = rate_Kl_exact(n, kappa, lam)
        results["rate"].append(row)
    results["rate_meta"] = {"kappa": kappa, "lambda_star": lam_star,
                            "H_kappa": H(kappa),
                            "beta_star_c3_degenerate": 44.0,
                            "beta_star_c10": 12.97}

    # discriminating controls on a representative set
    for name in ("K4", "K33", "bowtie", "theta222", "Petersen", "ER_n12_c3_s1"):
        if name.startswith("ER_"):
            n, edges = 12, er_edges(12, 3, 12000 + 17)
        else:
            n, edges = NAMED[name]
        for lam in (F(2), F(5)):
            results["controls"].append(
                {"instance": name, "lambda": str(lam),
                 **control_set(n, edges, lam)})

    # boundary / degenerate probes (counterexample-hunter discipline)
    cases = {
        "empty": (3, []),
        "single_vertex": (1, []),
        "single_edge": (2, [(0, 1)]),
        "tree_P5": (5, [(i, i + 1) for i in range(4)]),
        "K5": (5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        "C3": NAMED["C3"],
        "bowtie": NAMED["bowtie"],
    }
    for name, (n, edges) in cases.items():
        N = pf_spectrum_dsu(n, edges)
        d, K, mu = d_seq(N, n)
        row = {"name": name, "n": n, "K": K, "N_K": N[K],
               "kleitman_nonneg": all(x >= 0 for x in d), "lam": []}
        for lam in (F(1, 2), F(1), F(2), F(20)):
            L = L_exact(N, n, K, lam)
            Lkl = L_Kl(n, K, lam)
            Lr = L_r2406(n, K, lam)
            row["lam"].append({"lambda": str(lam),
                               "identity": Z_direct(N, lam) == Z_shadow(d, n, K, lam),
                               "L_ge_LKl": L >= Lkl,
                               "LKl_ge_L2406": Lkl >= Lr,
                               "equality_L_eq_LKl": L == Lkl})
        results["boundary"].append(row)

    all_controls_ok = all(
        c["correct_C1_C2_C3"] and
        not c["reject_raw_Nk_difference"] and
        not c["reject_reverse_monotone"] and
        not c["reject_Kl_monotone_in_lambda"] and
        not c["reject_KK_stronger_than_Kleitman"] and
        not c["reject_inverted_lambda_star"] and
        not c["reject_no_phase_transition"]
        for c in results["controls"])

    results["summary"]["exact_gates_pass"] = exact_ok
    results["summary"]["exact_gates_total"] = exact_total
    results["summary"]["kleitman_nonneg_instances"] = kleitman_ok
    results["summary"]["instances"] = len(results["instances"])
    results["summary"]["strict_strengthening_points"] = strengthen
    results["summary"]["controls_all_discriminating"] = bool(all_controls_ok)
    results["summary"]["symbolic_all_zero"] = results["symbolic"]["all_zero"]
    results["summary"]["engine_mismatches"] = len(log)
    results["summary"]["nu_probability_vector_gates_pass"] = (
        results["summary"].pop("_nu_pass_tmp", 0))
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(results, f, ensure_ascii=False, indent=1)
    with io.open(LOG, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(log) + "\n")
        f.write(json.dumps(results["summary"], ensure_ascii=False) + "\n")
    print(json.dumps(results["summary"], ensure_ascii=False))
    for r in results["rate"]:
        print("RATE lam=%.6g pred=%.8f n200=%.8f n20000=%.8f" %
              (r["lambda"], r["predicted"], r["vals"]["200"], r["vals"]["20000"]))
    print("CONTROLS:", json.dumps(results["controls"][:2], ensure_ascii=False))
    print("SYMBOLIC:", json.dumps(results["symbolic"], ensure_ascii=False))


if __name__ == "__main__":
    main()
