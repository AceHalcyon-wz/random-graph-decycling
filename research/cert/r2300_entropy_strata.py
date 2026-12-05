# -*- coding: utf-8 -*-
"""R2300b: exact entropy/stratification identity for (L), after Gupta's variance term.

Objects (section 2.2 / R2175-A): A_k = {A subset V : |A|=k, G[A] pseudoforest},
N_k=|A_k|, mu_k=N_k/binom(n,k), pi_k=(k+1)N_{k+1}/((n-k)N_k) = mu_{k+1}/mu_k
(the "addable probability", D-366), Lambda_k=-log pi_k, K=k_max.

NEW EXACT IDENTITY (telescope + Jensen in one line):
   log N_K = log binom(n,K) - sum_{k<K} Lambda_k
           = [ log binom(n,K) + K log bar_pi ] - D,
   bar_pi = (1/K) sum_{k<K} pi_k,
   D = sum_{k<K} (-log pi_k) + K log bar_pi >= 0   (Jensen / log-sum inequality).

Consequences (all verified exactly on finite n below):
 (E1) telescope identity (fraction-exact).
 (E2) D >= 0, with second-order expansion D ~ (K/2) Var(pi)/bar_pi^2 :
      the stratum-mixing VARIANCE term, exactly the object that Gupta isolates
      as -Var(m) and Tang-Zhang Remark 1.7 says is lost by truncation.
 (E3) NEW unconditional per-graph upper bound  N_K <= binom(n,K) bar_pi^K.
      Hence (L) reduces to estimating ONE first moment bar_pi plus controlling
      the divergence D, instead of a full layer-by-layer profile law (GAP-42).
 (E4) (L) <=> D = log binom(n,K) + K log bar_pi - o(n).
 (E5) log-concavity of mu_k (pi_k non-increasing) is tested; violations
      counted.  If pi_k were non-increasing, D would be controlled by endpoints.

All N_k are computed by exact subset enumeration with a per-component cycle
counter (no sampling, no floating point in the counting).  Logs use mpmath
dps=60.  Output: research/cert/r2300_entropy_strata.json
"""
import json
import math
import os
from fractions import Fraction

import mpmath as mp
import numpy as np

from r2290_square_cert import named

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 60


def pseudoforest_Nk(n, edges):
    N = [0] * (n + 1)
    m = len(edges)
    for mask in range(1 << n):
        k = bin(mask).count("1")
        par = list(range(n))
        cyc = [0] * n
        ok = True
        for (u, v) in edges:
            if not ((mask >> u) & 1 and (mask >> v) & 1):
                continue
            a, b = u, v
            while par[a] != a:
                a = par[a]
            while par[b] != b:
                b = par[b]
            if a == b:
                cyc[a] += 1
                if cyc[a] > 1:
                    ok = False
                    break
            else:
                par[a] = b
                cyc[b] += cyc[a]
                if cyc[b] > 1:
                    ok = False
                    break
        if ok:
            N[k] += 1
    return N


def er_graph(n, c, seed):
    rng = np.random.default_rng(seed)
    p = c / n
    E = [(i, j) for i in range(n) for j in range(i + 1, n)
         if rng.random() < p]
    return E


def analyse(name, n, edges):
    N = pseudoforest_Nk(n, edges)
    K = max(k for k in range(n + 1) if N[k] > 0)
    assert N[K] > 0 and all(N[j] == 0 for j in range(K + 1, n + 1))
    mu = [Fraction(N[k], math.comb(n, k)) for k in range(K + 1)]
    pi = [mu[k + 1] / mu[k] for k in range(K)]
    bar = sum(pi, Fraction(0)) / K
    lam = [-mp.log(mp.mpf(p.numerator) / mp.mpf(p.denominator)) for p in pi]
    sumLam = sum(lam, mp.mpf(0))
    logbinom = mp.log(mp.mpf(math.comb(n, K)))
    logNK = mp.log(mp.mpf(N[K]))
    tel = (logbinom - logNK) - sumLam        # E1: must be 0
    D = sumLam + K * mp.log(mp.mpf(bar.numerator) / mp.mpf(bar.denominator))
    barpf = mp.mpf(bar.numerator) / mp.mpf(bar.denominator)
    varpi = sum((mp.mpf(p.numerator) / mp.mpf(p.denominator) - barpf) ** 2
                for p in pi) / K
    second = (K / 2) * varpi / barpf ** 2
    # E3 unconditional bound
    bound = mp.mpf(math.comb(n, K)) * barpf ** K
    viol = sum(1 for k in range(K - 1) if pi[k] < pi[k + 1])
    return {
        "name": name, "n": n, "m": len(edges), "K": K, "N_K": N[K],
        "E1_telescope_log_residual": mp.nstr(tel, 12),
        "sum_Lambda": mp.nstr(sumLam, 18),
        "log_binom": mp.nstr(logbinom, 18),
        "bar_pi": mp.nstr(barpf, 18),
        "D_divergence": mp.nstr(D, 18),
        "D_nonneg": bool(D >= -mp.mpf("1e-40")),
        "D_over_n": mp.nstr(D / n, 12),
        "second_order_varpi": mp.nstr(varpi, 12),
        "second_order_approx": mp.nstr(second, 12),
        "E3_bound": mp.nstr(bound, 12),
        "E3_holds": bool(bound >= N[K] - 1),
        "pi_nonincreasing_violations": viol,
        "pi_first": mp.nstr(mp.mpf(pi[0].numerator) / mp.mpf(pi[0].denominator), 10),
        "pi_last": mp.nstr(mp.mpf(pi[-1].numerator) / mp.mpf(pi[-1].denominator), 10),
        "profile": [float(mp.mpf(p.numerator) / mp.mpf(p.denominator)) for p in pi],
    }


def main():
    todo = []
    for n in (10, 12, 14, 16):
        for c in (3, 4, 6):
            for seed in (1, 2):
                todo.append((f"ER_n{n}_c{c}_s{seed}", n, er_graph(n, c, seed)))
    for name in ("K4", "K5", "K33", "Petersen", "prism", "Q3"):
        E = named()[name]
        n = max(max(e) for e in E) + 1
        if n <= 16:
            todo.append((name, n, E))
    out = []
    for i, (name, n, E) in enumerate(todo):
        r = analyse(name, n, E)
        out.append(r)
        print(name, "K=", r["K"], "N_K=", r["N_K"],
              "D/n=", r["D_over_n"], "E3=", r["E3_holds"],
              "viol=", r["pi_nonincreasing_violations"], flush=True)
    summary = {
        "cases": len(out),
        "E1_all_exact": all(abs(float(r["E1_telescope_log_residual"])) < 1e-30 for r in out),
        "E2_D_nonneg": sum(1 for r in out if r["D_nonneg"]),
        "E3_bound_holds": sum(1 for r in out if r["E3_holds"]),
        "pi_logconcave_violation_cases": sum(1 for r in out if r["pi_nonincreasing_violations"] > 0),
        "D_over_n_range": [min(float(r["D_over_n"]) for r in out),
                           max(float(r["D_over_n"]) for r in out)],
    }
    p = os.path.join(HERE, "r2300_entropy_strata.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"summary": summary, "detail": out}, fh, ensure_ascii=False, indent=1)
    print(json.dumps(summary, ensure_ascii=False, indent=1), flush=True)


if __name__ == "__main__":
    main()
