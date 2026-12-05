# R2428-C: exact verification of the roles of the two nonnegative carriers
# L_n = (1/n) log ( Z / (N_K lam^K) ),  U_n = (1/n) log ( (1+lam)^n / Z ),
# Z = sum_k N_k lam^k, on exact finite graphs, for rational lam.
# Question: at large lam (physical regime), which carrier carries the whole
# obligation Sigma_n - L_n - U_n = (1/n) log N_K ?
# GAP-11 states the remaining duty is a lower bound L_n >= H(kappa)-o(1);
# R2407-A(iv) states L_n -> 0 for lam >= lam^* = kappa/(1-kappa).
# Exact: python Fraction, no float.
import json
import math
import os
import random
from fractions import Fraction

OUT = "decycling_results/finiten/r2428_carrier_roles.json"
os.makedirs(os.path.dirname(OUT), exist_ok=True)


def comb(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def exact_N(n, edges):
    N = [0] * (n + 1)
    for mask in range(1 << n):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        ec = {}
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                a, b = find(u), find(v)
                if a != b:
                    par[b] = a
        vc = {}
        for v in range(n):
            if (mask >> v) & 1:
                r = find(v)
                vc[r] = vc.get(r, 0) + 1
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                r = find(u)
                ec[r] = ec.get(r, 0) + 1
        if all(ec.get(r, 0) <= vc[r] for r in vc):
            N[mask.bit_count()] += 1
    K = max(k for k in range(n + 1) if N[k] > 0)
    return N, K


def carriers(N, K, lam, n):
    Z = sum(Fraction(N[k], 1) * Fraction(lam) ** k for k in range(K + 1))
    L = Fraction(Z, N[K] * Fraction(lam) ** K)
    U = Fraction(Fraction(1 + lam) ** n, 1) / Z
    # exact product identity: L * U = (1+lam)^n / (N_K lam^K)
    prod = Fraction(1 + lam) ** n / (N[K] * Fraction(lam) ** K)
    assert L * U == prod, "carrier product identity failed"
    Sigma = Fraction(1 + lam) ** n  # only for log
    return L, U, Z, prod


def main():
    graphs = {}
    graphs["K4"] = (4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    graphs["K5"] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    graphs["K33"] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    graphs["W4"] = (5, [(0, i) for i in range(1, 5)] +
                    [(1, 2), (2, 3), (3, 4), (4, 1)])
    graphs["bowtie"] = (5, [(0, 1), (1, 2), (0, 2), (0, 3), (0, 4), (3, 4)])
    for n, c, seed in [(8, 3, 1), (9, 3, 2), (10, 3, 3), (10, 4, 1)]:
        rng = random.Random(n * 100 + c * 10 + seed)
        graphs[f"er_n{n}_c{c}_s{seed}"] = (
            n, [(i, j) for i in range(n) for j in range(i + 1, n)
                if rng.random() < c / n])
    rows = []
    for name, (n, ed) in graphs.items():
        N, K = exact_N(n, ed)
        if K == n:
            continue
        kappa = Fraction(K, n)
        lam_star = kappa / (1 - kappa)
        for lam in [Fraction(1), Fraction(2), Fraction(5), Fraction(20),
                    Fraction(1000), Fraction(10 ** 19)]:
            L, U, Z, prod = carriers(N, K, lam, n)
            # exact rational comparisons with the threshold lam*
            phase = "upper" if lam >= lam_star else "lower"
            # Sigma_n = log(1+lam) - (K/n) log lam ; use high-precision mpmath
            # ONLY for the displayed rate, not for any gate decision.
            import mpmath as mp
            mp.mp.dps = 60
            Sn = mp.log(1 + mp.mpf(lam.numerator) / lam.denominator) \
                - mp.mpf(K) / n * mp.log(mp.mpf(lam.numerator) / lam.denominator)
            lL = mp.log(mp.mpf(L.numerator) / L.denominator) / n
            lU = mp.log(mp.mpf(U.numerator) / U.denominator) / n
            lNK = mp.log(N[K]) / n
            rows.append({
                "name": name, "n": n, "K": K, "N_K": N[K],
                "lam": str(lam), "phase": phase,
                "lam_star": str(lam_star),
                "L_n": float(lL), "U_n": float(lU),
                "Sigma_n": float(Sn),
                "logNK_over_n": float(lNK),
                "identity_residual": float(Sn - lL - lU - lNK),
                "L_plus_U": float(lL + lU),
                "Sigma_minus_logNK": float(Sn - lNK),
            })
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump({"rows": rows,
                   "note": "mpmath only for displayed rates; all identities exact Fraction"},
                  f, ensure_ascii=False, indent=1)
    print("WROTE", OUT, "rows", len(rows))
    # summary at the largest lam
    for r in rows:
        if r["lam"] == str(Fraction(10 ** 19)):
            print(f"{r['name']:16s} L={r['L_n']:.6f} U={r['U_n']:.6f} "
                  f"Sigma={r['Sigma_n']:.6f} logNK/n={r['logNK_over_n']:.6f} "
                  f"resid={r['identity_residual']:.2e}")


if __name__ == "__main__":
    main()
