# R2428-B: h-vector h_j=[w^j]Q(w), Q(w)=sum_k N_k w^k (1-w)^(K-k),
# of the pseudoforest simplicial complex A={A: G[A] pf}.
# Question (new coordinate): is h_j >= 0 for all j? is (h_j) log-concave?
# If h >= 0 then N_K = sum_j h_j is a manifestly nonnegative finite sum
# and (L) reduces to the rate of a single h-coefficient -- no signed cancellation.
# Exact only: python int / sympy / Fraction. No float in the gate.
import json
import math
import os
import random
from fractions import Fraction

import sympy as sp

OUT = "decycling_results/finiten/r2428_hvector_sign.json"
LOG = "logs/r2428_hvector_sign.log"
os.makedirs(os.path.dirname(OUT), exist_ok=True)
os.makedirs(os.path.dirname(LOG), exist_ok=True)
_lg = open(LOG, "w", encoding="utf-8", newline="\n")


def log(s):
    _lg.write(str(s) + "\n")
    _lg.flush()
    print(s, flush=True)


def comb(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def exact_N(n, edges):
    N = [0] * (n + 1)
    s_min, w_smin = None, 0
    for mask in range(1 << n):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        e_in = 0
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                e_in += 1
                a, b = find(u), find(v)
                if a != b:
                    par[b] = a
        vc, ec = {}, {}
        for v in range(n):
            if (mask >> v) & 1:
                r = find(v)
                vc[r] = vc.get(r, 0) + 1
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                r = find(u)
                ec[r] = ec.get(r, 0) + 1
        k = mask.bit_count()
        if all(ec.get(r, 0) <= vc[r] for r in vc):
            N[k] += 1
        if e_in > k:
            if s_min is None or k < s_min:
                s_min, w_smin = k, 1
            elif k == s_min:
                w_smin += 1
    K = max(k for k in range(n + 1) if N[k] > 0)
    return N, K, n - K, s_min, w_smin


def h_vector(N, K):
    w = sp.symbols("w")
    Q = sp.Poly(sum(sp.Integer(N[k]) * w**k * (1 - w) ** (K - k)
                    for k in range(K + 1)), w)
    h = [int(Q.coeff_monomial(w**j)) if j <= Q.degree() else 0
         for j in range(K + 1)]
    return h, Q


def graphs():
    G = {}
    G["C3"] = (3, [(0, 1), (1, 2), (0, 2)])
    G["C4"] = (4, [(0, 1), (1, 2), (2, 3), (0, 3)])
    G["C5"] = (5, [(i, (i + 1) % 5) for i in range(5)])
    G["C6"] = (6, [(i, (i + 1) % 6) for i in range(6)])
    G["C7"] = (7, [(i, (i + 1) % 7) for i in range(7)])
    G["K4"] = (4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    G["K5"] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    G["K4minus"] = (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)])
    G["bowtie"] = (5, [(0, 1), (1, 2), (0, 2), (0, 3), (0, 4), (3, 4)])
    G["twoK4"] = (7, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3),
                      (3, 4), (3, 5), (3, 6), (4, 5), (4, 6), (5, 6)])
    G["K33"] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    G["W4"] = (5, [(0, i) for i in range(1, 5)] +
               [(1, 2), (2, 3), (3, 4), (4, 1)])
    G["W5"] = (6, [(0, i) for i in range(1, 6)] +
               [(i, i + 1) for i in range(1, 5)] + [(5, 1)])
    G["theta222"] = (8, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
                         (0, 6), (6, 7), (7, 3)])
    G["P4"] = (4, [(0, 1), (1, 2), (2, 3)])
    G["tri_plus_tail"] = (5, [(0, 1), (1, 2), (0, 2), (0, 3), (3, 4)])
    G["K5minus"] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)
                        if (i, j) != (3, 4)])
    G["diamond_chain"] = (6, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3),
                              (3, 4), (3, 5), (4, 5)])
    G["petersen_minus"] = (8, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
                               (0, 5), (1, 6), (2, 7), (3, 5), (4, 6)])
    for n in (6, 7, 8, 9, 10):
        for c in (3, 4, 6):
            for seed in (1, 2, 3):
                rng = random.Random(1000 * n + 10 * c + seed)
                ed = [(i, j) for i in range(n) for j in range(i + 1, n)
                      if rng.random() < c / n]
                G[f"er_n{n}_c{c}_s{seed}"] = (n, ed)
    return G


def main():
    rows = []
    n_neg_graphs = 0
    n_lc_violations = 0
    n_instances = 0
    first_neg_global = None
    # control: deliberately wrong h computations must disagree
    ctl = {"C1_wrong_gauge": 0, "C2_cj_instead": 0,
           "C3_E0_as_K": 0, "C4_truncated": 0}
    for name, (n, ed) in graphs().items():
        N, K, E0, smin, w_smin = exact_N(n, ed)
        if E0 == 0 or smin is None:
            continue
        h, Q = h_vector(N, K)
        assert h[0] == 1, (name, "h0")
        assert sum(h) == N[K], (name, "h-sum != N_K", sum(h), N[K])
        # universal head check (R2428-A)
        head_ok = True
        for j in range(0, min(smin, K + 1)):
            if h[j] != comb(E0 + j - 1, j):
                head_ok = False
        assert head_ok, (name, "R2428-A head failed", h[:smin + 1], E0, smin)
        neg = [j for j in range(K + 1) if h[j] < 0]
        lc_viol = [j for j in range(1, K)
                   if h[j] ** 2 < h[j - 1] * h[j + 1]]
        if neg:
            n_neg_graphs += 1
            if first_neg_global is None or neg[0] < first_neg_global:
                first_neg_global = neg[0]
        if lc_viol:
            n_lc_violations += 1
        n_instances += 1
        # controls (exact disagreement)
        w = sp.symbols("w")
        # C1: wrong gauge (1-w)^{E0} I_H(w/(1-w)) with n instead of K
        wrong1 = sp.Poly(sum(sp.Integer(N[k]) * w**k * (1 - w) ** (n - k)
                             for k in range(K + 1)), w)
        h1 = [int(wrong1.coeff_monomial(w**j)) if j <= wrong1.degree() else 0
              for j in range(n + 1)]
        if h1[:K + 1] != h:
            ctl["C1_wrong_gauge"] += 1
        # C2: c_j = power-basis coefficients of M_H = (1-w)^{E0} Q(w)
        MH = sp.Poly(sp.expand((1 - w) ** E0 * Q.as_expr()), w)
        c = [int(MH.coeff_monomial(w**j)) if j <= MH.degree() else 0
             for j in range(n + 1)]
        if c[:K + 1] != h:
            ctl["C2_cj_instead"] += 1
        # C3: universal head with K instead of E0
        if any(comb(K + j - 1, j) != h[j]
               for j in range(0, min(smin, K + 1)) if j >= 1):
            ctl["C3_E0_as_K"] += 1
        # C4: drop the last term in Q
        Qtr = sp.Poly(sum(sp.Integer(N[k]) * w**k * (1 - w) ** (K - k)
                          for k in range(K)), w)
        htr = [int(Qtr.coeff_monomial(w**j)) if j <= Qtr.degree() else 0
               for j in range(K + 1)]
        if htr != h:
            ctl["C4_truncated"] += 1
        rows.append({
            "name": name, "n": n, "K": K, "E0": E0, "s_min": smin,
            "w_smin": w_smin, "N_K": N[K],
            "h": h, "n_neg": len(neg), "first_neg": neg[0] if neg else None,
            "min_h": min(h), "lc_violations": len(lc_viol),
            "max_h": max(h), "h_at_smin": h[smin] if smin <= K else None,
        })
        log(f"{name}: n={n} K={K} E0={E0} s_min={smin} N_K={N[K]} "
            f"neg={len(neg)} first={neg[0] if neg else None} "
            f"lcviol={len(lc_viol)} min_h={min(h)}")

    out = {
        "object": "h-vector of the pseudoforest simplicial complex",
        "n_instances": n_instances,
        "n_graphs_with_negative_h": n_neg_graphs,
        "n_graphs_with_logconcavity_violation": n_lc_violations,
        "first_negative_index_global": first_neg_global,
        "controls_rejected": ctl,
        "rows": rows,
        "arithmetic": "python int / sympy exact; no float in gate",
    }
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    log(f"DONE instances={n_instances} neg_graphs={n_neg_graphs} "
        f"lc_viol_graphs={n_lc_violations} ctl={ctl} JSON={OUT}")


if __name__ == "__main__":
    main()
