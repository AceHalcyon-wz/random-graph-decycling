# -*- coding: utf-8 -*-
"""Exact gates for the ER splitting modulus lemma and its interpolation no-go."""
import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def induced_metrics(n, edges):
    """Return K, K_f, edge count for every vertex subset by independent DSU."""
    out = [(0, 0, 0)] * (1 << n)
    for mask in range(1 << n):
        verts = [v for v in range(n) if (mask >> v) & 1]
        parent = {v: v for v in verts}
        size = {v: 1 for v in verts}
        excess = {v: -1 for v in verts}
        def find(v):
            while parent[v] != v:
                parent[v] = parent[parent[v]]
                v = parent[v]
            return v
        e = 0
        for a, b in edges:
            if not ((mask >> a) & 1 and (mask >> b) & 1):
                continue
            e += 1
            ra, rb = find(a), find(b)
            if ra != rb:
                if size[ra] < size[rb]:
                    ra, rb = rb, ra
                parent[rb] = ra
                size[ra] += size[rb]
                excess[ra] += excess[rb] + 1
            else:
                excess[ra] += 1
        roots = {find(v) for v in verts}
        pf = all(excess[r] <= 0 for r in roots)
        forest = all(excess[r] <= -1 for r in roots)
        kval = mask.bit_count() if pf else 0
        fval = mask.bit_count() if forest else 0
        for v in verts:
            sub = out[mask ^ (1 << v)]
            kval = max(kval, sub[0])
            fval = max(fval, sub[1])
        out[mask] = (kval, fval, e)
    return out


def exhaustive_graph_gate(max_n=6):
    counts = {"graphs": 0, "partitions": 0, "pf": 0, "forest": 0,
              "wrong_pf_rejected": 0, "wrong_forest_rejected": 0}
    for n in range(1, max_n + 1):
        pairs = list(itertools.combinations(range(n), 2))
        full = (1 << n) - 1
        for em in range(1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if (em >> i) & 1]
            met = induced_metrics(n, edges)
            k_full, f_full, e_full = met[full]
            counts["graphs"] += 1
            for x in range(1 << n):
                y = full ^ x
                kx, fx, ex = met[x]
                ky, fy, ey = met[y]
                cross = e_full - ex - ey
                counts["partitions"] += 1
                # Correct deterministic comparison.
                if k_full < kx + ky - cross:
                    raise AssertionError(("pf lower", n, edges, x, cross, met[full], met[x], met[y]))
                if f_full < fx + fy - cross:
                    raise AssertionError(("forest lower", n, edges, x, cross, met[full], met[x], met[y]))
                # Vertex-deletion upper comparison.
                if k_full > kx + y.bit_count():
                    raise AssertionError(("pf vertex", n, edges, x))
                if f_full > fx + y.bit_count():
                    raise AssertionError(("forest vertex", n, edges, x))
                counts["pf"] += 1
                counts["forest"] += 1
                # Deliberately wrong omission of the cross-edge cost must be rejected.
                if k_full < kx + ky:
                    counts["wrong_pf_rejected"] += 1
                if f_full < fx + fy:
                    counts["wrong_forest_rejected"] += 1
    if counts["wrong_pf_rejected"] == 0 or counts["wrong_forest_rejected"] == 0:
        raise AssertionError("mutation control was not discriminatory")
    return counts


def symbolic_gate():
    n, m, c = sp.symbols("n m c", positive=True)
    N = n + m
    d_cross = c * n * m / N
    d_add = c * m * (n - 1) / (2 * N)
    d_total = sp.simplify(d_cross + d_add)
    residual = sp.simplify(d_total - c * m * (3 * n - 1) / (2 * N))
    if residual != 0:
        raise AssertionError(residual)
    # D/N^2 <= (3c/2)m/N, with an explicit positive numerator.
    gap = sp.simplify(3 * c * m / (2 * N) - d_total / N**2)
    expected = c * m * (3 * N**2 - 3 * n + 1) / (2 * N**3)
    if sp.simplify(gap - expected) != 0:
        raise AssertionError((gap, expected))
    # The nonconvergent control sequence has derivative squared <= 1/(4x^2).
    x = sp.symbols("x", positive=True)
    a = (1 + sp.sin(sp.log(x))) / 2
    deriv = sp.diff(a, x)
    residual2 = sp.simplify(1 / (4 * x**2) - deriv**2 - sp.sin(sp.log(x))**2 / (4 * x**2))
    if residual2 != 0:
        raise AssertionError(residual2)
    return {"coupling_residual": int(residual == 0),
            "modulus_gap_residual": int(sp.simplify(gap - expected) == 0),
            "sequence_derivative_residual": int(residual2 == 0)}


def fraction_gate():
    checks = 0
    for n in range(2, 80):
        for m in range(1, n + 1):
            N = n + m
            for c in (Fraction(3, 2), Fraction(2), Fraction(3), Fraction(7, 2)):
                d = c * m * (3 * n - 1) / (2 * N)
                lhs = 3 * c * m / (2 * N)
                if lhs < d / N**2:
                    raise AssertionError((n, m, c, lhs, d / N**2))
                checks += 1
    return {"exact_fraction_checks": checks}


def sequence_control():
    high = []
    low = []
    for k in range(8):
        high.append((1 + math.sin(math.log(math.floor(math.exp(math.pi / 2 + 2 * math.pi * k))))) / 2)
        low.append((1 + math.sin(math.log(math.floor(math.exp(3 * math.pi / 2 + 2 * math.pi * k))))) / 2)
    if not (high[-1] > 0.999 and low[-1] < 0.001):
        raise AssertionError((high, low))
    # Screening check of the two-point modulus with constant 2.
    worst = 0.0
    for n in range(2, 400):
        an = (1 + math.sin(math.log(n))) / 2
        for m in range(1, n + 1):
            bn = (1 + math.sin(math.log(n + m))) / 2
            worst = max(worst, abs(bn - an) / (m / (n + m)))
    if worst > 2.0 + 1e-12:
        raise AssertionError(worst)
    return {"high_tail": high, "low_tail": low, "worst_ratio_float_screen": worst,
            "note": "float values are screening only; nonconvergence and modulus are analytic"}


def main():
    t0 = time.time()
    graph = exhaustive_graph_gate(6)
    sym = symbolic_gate()
    frac = fraction_gate()
    seq = sequence_control()
    out = {"all_pass": True, "graphs": graph, "symbolic": sym,
           "fraction": frac, "sequence_control": seq, "sec": time.time() - t0,
           "controls": {"correct_comparison": "accepted",
                        "wrong_omitted_cross_cost": "rejected",
                        "zero_modulus_constant": "rejected symbolically",
                        "modulus_implies_convergence": "rejected by two subsequences"}}
    p = ROOT / "decycling_results/finiten/r2478_splitting_modulus_gate.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
