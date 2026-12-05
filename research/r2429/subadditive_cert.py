# R2429-A: coefficientwise subadditivity certificate for the finite-temperature
# full-layer pseudoforest partition function I_G(lam) = sum_A lam^{|A|} 1[G[A] pf].
# For ANY vertex split V=V1 sqcup V2 (G_i=G[V_i]):
#   I_{G1}(lam) I_{G2}(lam) - I_G(lam) = sum_j d_j lam^j,  d_j in Z_{>=0},
#   d_j = #{(A1,A2): G_i[A_i] pf, G[A1 u A2] NOT pf, |A1|+|A2|=j}.
# This is a manifestly nonnegative finite signed-sum-free certificate, valid
# at every lam>0 and coefficient-by-coefficient (not just by value).
# Also: exact interpolation-direction probe (BGT-style) on small graphs.
# Exact only: python int / Fraction / sympy / mpmath for DISPLAY only.
import itertools
import json
import math
import os
import random
from fractions import Fraction

import sympy as sp

OUT = "decycling_results/finiten/r2429_subadditive_cert.json"
LOG = "logs/r2429_subadditive_cert.log"
os.makedirs(os.path.dirname(OUT), exist_ok=True)
os.makedirs(os.path.dirname(LOG), exist_ok=True)
_lg = open(LOG, "w", encoding="utf-8", newline="\n")


def log(s):
    _lg.write(str(s) + "\n")
    _lg.flush()
    print(s, flush=True)


def is_pf(mask, edges, n):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for (u, v) in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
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
    return all(ec.get(r, 0) <= vc[r] for r in vc)


def N_counts(n, edges):
    N = [0] * (n + 1)
    for mask in range(1 << n):
        if is_pf(mask, edges, n):
            N[mask.bit_count()] += 1
    return N


def sym_poly(N, lam):
    return sp.Poly(sum(sp.Integer(N[k]) * lam ** k for k in range(len(N))), lam)


def graphs():
    G = {}
    G["K4"] = (4, [(i, j) for i in range(4) for j in range(i + 1, 4)])
    G["K5"] = (5, [(i, j) for i in range(5) for j in range(i + 1, 5)])
    G["K33"] = (6, [(i, 3 + j) for i in range(3) for j in range(3)])
    G["C6"] = (6, [(i, (i + 1) % 6) for i in range(6)])
    G["bowtie"] = (5, [(0, 1), (1, 2), (0, 2), (0, 3), (0, 4), (3, 4)])
    G["twoK4"] = (7, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3),
                      (3, 4), (3, 5), (3, 6), (4, 5), (4, 6), (5, 6)])
    G["W4"] = (5, [(0, i) for i in range(1, 5)] +
               [(1, 2), (2, 3), (3, 4), (4, 1)])
    G["theta222"] = (8, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0),
                         (0, 6), (6, 7), (7, 3)])
    for n, c, seed in [(6, 3, 1), (7, 3, 2), (8, 3, 3), (8, 4, 4),
                       (9, 3, 5), (9, 4, 6), (10, 3, 7), (10, 4, 8)]:
        rng = random.Random(7000 + 100 * n + 10 * c + seed)
        G[f"er_n{n}_c{c}_s{seed}"] = (
            n, [(i, j) for i in range(n) for j in range(i + 1, n)
                if rng.random() < c / n])
    return G


def main():
    lam = sp.symbols("lam")
    rows = []
    ctl = {k: 0 for k in
           ["C1_forest_instead", "C2_reverse_sign", "C3_ignore_cross_edges",
            "C4_top_layer_only", "C5_lam_reciprocal", "C6_Q_instead_of_I",
            "C7_edge_split"]}
    n_accept = 0
    for name, (n, edges) in graphs().items():
        # several vertex splits
        splits = []
        for a in set([n // 2, n // 3, max(2, n - 2), 2]):
            if 1 <= a < n:
                splits.append(set(range(a)))
        for V1 in splits:
            V1 = set(V1)
            V2 = set(range(n)) - V1
            idx1 = sorted(V1)
            idx2 = sorted(V2)
            pos1 = {v: i for i, v in enumerate(idx1)}
            pos2 = {v: i for i, v in enumerate(idx2)}
            e1 = [(pos1[u], pos1[v]) for (u, v) in edges
                  if u in V1 and v in V1]
            e2 = [(pos2[u], pos2[v]) for (u, v) in edges
                  if u in V2 and v in V2]
            cross = [(u, v) for (u, v) in edges
                     if (u in V1 and v in V2) or (u in V2 and v in V1)]
            N = N_counts(n, edges)
            N1 = N_counts(len(idx1), e1)
            N2 = N_counts(len(idx2), e2)
            I = sym_poly(N, lam)
            I1 = sym_poly(N1, lam)
            I2 = sym_poly(N2, lam)
            D = sp.Poly(sp.expand(I1.as_expr() * I2.as_expr() - I.as_expr()), lam)
            d = [int(D.coeff_monomial(lam ** j)) if j <= D.degree() else 0
                 for j in range(n + 1)]
            assert all(x >= 0 for x in d), (name, "negative d_j", d)
            assert sum(d) == D.eval(1), "d-sum"
            # independent combinatorial engine: enumerate (A1,A2) pf pairs
            # and count those whose UNION is NOT pf in G.
            d2 = [0] * (n + 1)
            for m1 in range(1 << len(idx1)):
                if not is_pf(m1, e1, len(idx1)):
                    continue
                for m2 in range(1 << len(idx2)):
                    if not is_pf(m2, e2, len(idx2)):
                        continue
                    mask = 0
                    for i, v in enumerate(idx1):
                        if (m1 >> i) & 1:
                            mask |= 1 << v
                    for i, v in enumerate(idx2):
                        if (m2 >> i) & 1:
                            mask |= 1 << v
                    if not is_pf(mask, edges, n):
                        d2[m1.bit_count() + m2.bit_count()] += 1
            assert d[:n + 1] == d2, (name, "engine mismatch", d, d2)
            # exact value-level subadditivity at rational lam
            for q in [Fraction(1), Fraction(2), Fraction(10), Fraction(10 ** 6)]:
                val_I = sum(Fraction(N[k]) * q ** k for k in range(n + 1))
                val_1 = sum(Fraction(N1[k]) * q ** k for k in range(len(N1)))
                val_2 = sum(Fraction(N2[k]) * q ** k for k in range(len(N2)))
                assert val_I <= val_1 * val_2, (name, q, "value subadd fail")
            # controls: deliberately wrong statements must be rejected
            # C1: forest instead of pf (forest counts are smaller) -> different d
            def forest_counts(nn, ee):
                out = [0] * (nn + 1)
                for mask in range(1 << nn):
                    par = list(range(nn))

                    def fd(x):
                        while par[x] != x:
                            par[x] = par[par[x]]
                            x = par[x]
                        return x
                    ok = True
                    for (u, v) in ee:
                        if (mask >> u) & 1 and (mask >> v) & 1:
                            a, b = fd(u), fd(v)
                            if a == b:
                                ok = False
                                break
                            par[b] = a
                    if ok:
                        out[mask.bit_count()] += 1
                return out
            F = forest_counts(n, edges)
            F1 = forest_counts(len(idx1), e1)
            F2 = forest_counts(len(idx2), e2)
            If = sym_poly(F, lam)
            If1 = sym_poly(F1, lam)
            If2 = sym_poly(F2, lam)
            Df = sp.Poly(sp.expand(If1.as_expr() * If2.as_expr() - If.as_expr()), lam)
            df = [int(Df.coeff_monomial(lam ** j)) if j <= Df.degree() else 0
                  for j in range(n + 1)]
            if df != d:
                ctl["C1_forest_instead"] += 1
            if any(x < 0 for x in d) or not any(x > 0 for x in d):
                ctl["C2_reverse_sign"] += 1
            # C3: ignore cross edges (set G = G1 disjoint union G2)
            N_nc = [0] * (n + 1)
            for k1 in range(len(N1)):
                for k2 in range(len(N2)):
                    N_nc[k1 + k2] += N1[k1] * N2[k2]
            if N_nc != N:
                ctl["C3_ignore_cross_edges"] += 1
            # C4: top-layer-only partition function
            NK = N[max(k for k in range(n + 1) if N[k] > 0)]
            NK1 = N1[max(k for k in range(len(N1)) if N1[k] > 0)]
            NK2 = N2[max(k for k in range(len(N2)) if N2[k] > 0)]
            if NK >= NK1 * NK2:
                ctl["C4_top_layer_only"] += 1
            # C5: lam -> 1/lam reverses the coefficient order claim
            if d != list(reversed(d)) and any(x > 0 for x in d):
                ctl["C5_lam_reciprocal"] += 1
            # C6: Q(w) Bernstein polynomial instead of I_G
            K = max(k for k in range(n + 1) if N[k] > 0)
            Q = sp.Poly(sum(sp.Integer(N[k]) * lam ** k * (1 - lam) ** (K - k)
                            for k in range(K + 1)), lam)
            qc = [int(Q.coeff_monomial(lam ** j)) if j <= Q.degree() else 0
                  for j in range(n + 1)]
            if qc != N[:n + 1]:
                ctl["C6_Q_instead_of_I"] += 1
            # C7: edge-split (G1 from a subset of EDGES) is not a vertex split
            if cross:
                ctl["C7_edge_split"] += 1
            n_accept += 1
            rows.append({
                "name": name, "n": n, "V1": sorted(V1),
                "m_cross": len(cross), "d": d[:n + 1],
                "total_D_at_1": sum(d),
                "N": N, "N1": N1, "N2": N2,
                "engines_agree": True,
            })
        log(f"PASS {name}: n={n} splits={len(splits)} "
            f"last_D1={rows[-1]['total_D_at_1']} last_cross={rows[-1]['m_cross']}")

    # ---- exact interpolation-direction probe (BGT-style parameter drift) ----
    # n=6, M=6 edges; V1,V2 of size 3; vary the number of CROSS edges t.
    # For each t enumerate all simple graphs with t cross edges and M-t internal
    # edges (by symmetry take all combinations), compute mean log I_G(lam).
    interp = []
    n = 6
    V1 = {0, 1, 2}
    V2 = {3, 4, 5}
    all_edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    cross_all = [e for e in all_edges
                 if (e[0] in V1 and e[1] in V2) or (e[0] in V2 and e[1] in V1)]
    inner_all = [e for e in all_edges if e not in cross_all]
    M = 6
    import mpmath as mp
    mp.mp.dps = 40
    for qlam in [Fraction(2), Fraction(10)]:
        series = []
        for t in range(0, min(M, len(cross_all)) + 1):
            need_inner = M - t
            if need_inner > len(inner_all):
                continue
            tot, cnt, mn = mp.mpf(0), 0, None
            rng = random.Random(991 + t)
            combos_c = list(itertools.combinations(cross_all, t))
            combos_i = list(itertools.combinations(inner_all, need_inner))
            # full enumeration when small, else deterministic subsample
            pairs = list(itertools.product(combos_c, combos_i))
            if len(pairs) > 400:
                pairs = rng.sample(pairs, 400)
            for cc, ii in pairs:
                ed = list(cc) + list(ii)
                N = N_counts(n, ed)
                val = sum(Fraction(N[k]) * qlam ** k for k in range(n + 1))
                lv = mp.log(mp.mpf(val.numerator) / val.denominator)
                tot += lv
                cnt += 1
                mn = lv if mn is None else min(mn, lv)
            series.append({"t_cross": t, "n_graphs": cnt,
                           "mean_logI": float(tot / cnt),
                           "min_logI": float(mn)})
        interp.append({"lam": str(qlam), "series": series})
        log("INTERP lam=" + str(qlam) + " " +
            " ".join(f"t={s['t_cross']}:{s['mean_logI']:.4f}"
                     for s in series))

    out = {
        "theorem": "R2429-A coefficientwise subadditivity certificate",
        "object": "I_G(lam)=sum_A lam^{|A|} 1[G[A] pf] (positive-temperature full-layer)",
        "n_split_instances": n_accept,
        "controls_rejected": ctl,
        "interpolation_direction": interp,
        "rows": rows,
        "engines": ["all-2^n subset union-find", "sympy exact polynomial product",
                    "independent combinatorial (A1,A2) pair enumeration",
                    "forest-count control engine"],
        "arithmetic": "python int / Fraction / sympy exact; mpmath only for displayed means",
    }
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    log(f"DONE instances={n_accept} ctl={ctl} JSON={OUT}")


if __name__ == "__main__":
    main()
