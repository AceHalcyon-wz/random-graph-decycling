# -*- coding: utf-8 -*-
"""R1307b: symbolic base lemma for the insertion induction.

Base lemma needed by R1307-A: for EVERY graph B on <= 4 vertices with a
designated edge e and designated terminal pair (a,b), and for ALL positive
edge weights, X(B,e; a,b) <= 0.

Strategy: enumerate all labelled configurations on 4 vertices
(graph, e_idx, unordered terminal pair), dedupe up to vertex relabelling,
expand X symbolically with sympy and test whether -X has all coefficients
non-negative (strong form).  Any configuration failing the coefficient test
is reported with its numeric value range (value-level fallback).

ASCII only.  Run:  python research/r1307b_sym_base.py
"""
import itertools
import json
import sys
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.paths import out  # noqa: E402


def X_sym(nv, edges, e_idx, a, b):
    """X(B,e) as a sympy expression in symbols w0..w_{m-1} (full weights)."""
    m = len(edges)
    A1 = B0 = A0 = B1 = sp.Integer(0)
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        for i in range(m):
            if mask >> i & 1:
                pu, pv = edges[i]
                ru, rv = find(pu), find(pv)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
        if not ok:
            continue
        w = sp.Integer(1)
        for i in range(m):
            if mask >> i & 1:
                w *= sp.Symbol("w%d" % i, positive=True)
        eps = (mask >> e_idx) & 1
        conn = (find(a) == find(b))
        if eps:
            if conn:
                B1 += w
            else:
                A1 += w
        else:
            if conn:
                B0 += w
            else:
                A0 += w
    return sp.expand(A1 * B0 - A0 * B1)


def canonical(graph_edges, e_idx, a, b, k=4):
    """Canonical form of (edge set, designated edge, terminal pair) under relabelling."""
    edge_set = set(graph_edges)
    order = sorted(edge_set)
    e = order[e_idx]
    best = None
    for perm in itertools.permutations(range(k)):
        es2 = sorted(tuple(sorted((perm[u], perm[v]))) for (u, v) in edge_set)
        e2 = tuple(sorted((perm[e[0]], perm[e[1]])))
        ab2 = tuple(sorted((perm[a], perm[b])))
        rep = (tuple(es2), e2, ab2)
        if best is None or rep < best:
            best = rep
    return best


def main():
    k = 4
    pairs = list(itertools.combinations(range(k), 2))
    seen = {}
    for bits in range(1 << len(pairs)):
        es = [pairs[i] for i in range(len(pairs)) if bits >> i & 1]
        if not es:
            continue
        for e_idx in range(len(es)):
            for a, b in itertools.combinations(range(k), 2):
                key = canonical(es, e_idx, a, b, k)
                if key not in seen:
                    seen[key] = (es, e_idx, a, b)
    print("[enum] canonical base configurations on 4 vertices:", len(seen), flush=True)
    bad_coeff = []
    worst_min = None
    for key, (es, e_idx, a, b) in sorted(seen.items()):
        expr = X_sym(k, es, e_idx, a, b)
        ws = [sp.Symbol("w%d" % i, positive=True) for i in range(len(es))]
        poly = sp.Poly(-expr, *ws)
        coeffs = poly.coeffs()
        if any(c < 0 for c in coeffs):
            bad_coeff.append({"edges": [list(x) for x in es], "e_idx": e_idx,
                              "ab": [a, b], "expr": str(expr)})
        # numeric spot check on a few weight vectors
        for wt in [(1, ) * len(es), (2,) * len(es), tuple(1 + (i % 3) for i in range(len(es)))]:
            val = int(expr.subs({ws[i]: wt[i] for i in range(len(es))}))
            if worst_min is None or val < worst_min:
                worst_min = val
            if val > 0:
                bad_coeff.append({"edges": [list(x) for x in es], "e_idx": e_idx,
                                  "ab": [a, b], "weights": wt, "X": val, "POSITIVE": True})
    print("[G1s] coefficient-level failures:", len(bad_coeff), flush=True)
    for r in bad_coeff[:10]:
        print("   ", r, flush=True)
    print("[G1s] min numeric X over spot checks:", worst_min, flush=True)
    res = {"round": "R1307b", "canonical_configs": len(seen),
           "coeff_failures": bad_coeff,
           "numeric_min_X": worst_min}
    p = out("finiten", "r1307b_sym_base.json")
    Path(p).write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    main()
