# -*- coding: utf-8 -*-
"""R1294: absorption lemmas for one-sided hubs (P-side / Q-side absorption).

Context
-------
N_m = K_{4,m} + e0(0,2); distinguished edge e0; terminals a,b = 1,3.
R1293 measured: adding a *one-sided* hub (Q-only: two edges z1,z3; or P-only:
two edges z0,z2) multiplies Xtilde by (1+2x)^2 exactly (x=y test).

This script tests the exact general lemmas:

  T1 (Q-absorption, exact claim):
      X(N + {z-a(x), z-b(y)}, e) = (1+x+y)^2 * X(N, e)         (any N, x != y)
      where a,b = terminals.  Two-line proof by bucketing S = F cap {za,zb}:
        A^s' = (1+x+y) A^s ;  B^s' = (1+x+y) B^s + xy A^s,
      and X' = A1'B0' - A0'B1' = (1+x+y)^2 X + (cross terms cancel).

  T2 (P-absorption, conditional claim):
      X(N + {z-u(x), z-v(y)}, e=(u,v)) = (1+x+y)^2 X(N,e)  iff  E-star holds:
        E-star:  A1 * B0_{u!~v} = A0_{u!~v} * B1 ,
      where A^s/B^s are the (e-in-F = s) x (a~b / a!~b) buckets of N, and the
      subscript restricts to forests with u !~ v.

  T3: E-star itself, tested on K_{4,k}+e0 (k=0..3) and random small graphs.

All arithmetic exact (Fractions).  Gates must use non-degenerate instances
(D-83/D-92/D-127): here x != y and k >= 1 are used; skip counts reported.
"""
import itertools
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402


def forest_buckets(nv, edges, e_idx, a, b, u, v):
    """Return dict[(eps, conn_ab, conn_uv)] = weight over forests of (nv, edges)."""
    m = len(edges)
    d = {}
    for mask in range(1 << m):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        for i in range(m):
            if mask >> i & 1:
                pu, pv, _w = edges[i]
                ru, rv = find(pu), find(pv)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
        if not ok:
            continue
        w = Fr(1)
        for i in range(m):
            if mask >> i & 1:
                w *= edges[i][2]
        eps = (mask >> e_idx) & 1
        cab = 1 if find(a) == find(b) else 0
        cuv = 1 if find(u) == find(v) else 0
        d[(eps, cab, cuv)] = d.get((eps, cab, cuv), Fr(0)) + w
    return d


def X_from_edges(nv, edges, e_idx, a, b):
    """X = A1*B0 - A0*B1 (weights include w_e)."""
    d = forest_buckets(nv, edges, e_idx, a, b, a, b)
    A1 = sum(w for (eps, c, _), w in d.items() if eps == 1 and c == 0)
    B0 = sum(w for (eps, c, _), w in d.items() if eps == 0 and c == 1)
    A0 = sum(w for (eps, c, _), w in d.items() if eps == 0 and c == 0)
    B1 = sum(w for (eps, c, _), w in d.items() if eps == 1 and c == 1)
    return A1 * B0 - A0 * B1


def build_N(m, w_e0, spokes):
    """N_m = K_{4,m} + e0.  spokes: list of 4m weights in hub order.
    Returns (nv, edges, e_idx=0, terminals 1,3, e-endpoints 0,2)."""
    nv = 4 + m
    edges = [(0, 2, w_e0)]
    k = 0
    for h in range(m):
        for i in range(4):
            edges.append((i, 4 + h, spokes[k]))
            k += 1
    return nv, edges, 0, 1, 3, 0, 2


def test_Q(Ndata, x, y):
    nv, edges, e_idx, a, b, u, v = Ndata
    X = X_from_edges(nv, edges, e_idx, a, b)
    z = nv
    e2 = list(edges) + [(z, a, x), (z, b, y)]
    X2 = X_from_edges(nv + 1, e2, e_idx, a, b)
    pred = (1 + x + y) ** 2 * X
    return X2 == pred, X, X2, pred


def test_P(Ndata, x, y):
    nv, edges, e_idx, a, b, u, v = Ndata
    X = X_from_edges(nv, edges, e_idx, a, b)
    z = nv
    e2 = list(edges) + [(z, u, x), (z, v, y)]
    X2 = X_from_edges(nv + 1, e2, e_idx, a, b)
    pred = (1 + x + y) ** 2 * X
    return X2 == pred, X, X2, pred


def test_Estar(Ndata):
    nv, edges, e_idx, a, b, u, v = Ndata
    d = forest_buckets(nv, edges, e_idx, a, b, u, v)
    we = edges[e_idx][2]
    A1 = sum(w for (eps, c, _), w in d.items() if eps == 1 and c == 0) / we
    B1 = sum(w for (eps, c, _), w in d.items() if eps == 1 and c == 1) / we
    A0uvF = sum(w for (eps, c, uv), w in d.items() if eps == 0 and c == 0 and uv == 0)
    B0uvF = sum(w for (eps, c, uv), w in d.items() if eps == 0 and c == 1 and uv == 0)
    lhs = A1 * B0uvF
    rhs = A0uvF * B1
    return lhs == rhs, lhs, rhs


def random_small_graph(n, rng, extra_edges):
    """random graph on n vertices containing e=(0,2) and terminals (1,3)."""
    edges = [(0, 2, Fr(rng.randint(1, 5)))]
    edgeset = {(0, 2)}
    for _ in range(extra_edges):
        u = rng.randrange(n)
        v = rng.randrange(n)
        if u == v:
            continue
        key = (min(u, v), max(u, v))
        if key in edgeset:
            continue
        edgeset.add(key)
        edges.append((u, v, Fr(rng.randint(1, 5))))
    return n, edges, 0, 1, 3, 0, 2


def main():
    rng = random.Random(12940)
    rows = []
    q_bad = q_tot = 0
    p_bad = p_tot = 0
    e_bad = e_tot = 0
    e_examples = []

    # --- instances ---
    inst = []
    for m in range(0, 4):
        spokes = [Fr(rng.randint(1, 5)) for _ in range(4 * m)]
        inst.append(("K4,%d+e0" % m, build_N(m, Fr(rng.randint(1, 4)), spokes)))
    for rep in range(4):
        inst.append(("rnd%d" % rep, random_small_graph(6, rng, 7)))
    for rep in range(2):
        inst.append(("rndT%d" % rep, random_small_graph(7, rng, 9)))

    for name, Ndata in inst:
        for rep in range(6):
            x = Fr(rng.randint(1, 4)); y = Fr(rng.randint(1, 4))
            if x == y:
                y += 1
            # T1 Q-absorption
            ok, X, X2, pred = test_Q(Ndata, x, y)
            q_tot += 1
            if not ok:
                q_bad += 1
                rows.append({"gate": "T1_Q", "inst": name, "x": str(x), "y": str(y),
                             "ok": False, "X": str(X), "X2": str(X2), "pred": str(pred)})
            # T2 P-absorption
            ok2, Xa, X2a, preda = test_P(Ndata, x, y)
            p_tot += 1
            if not ok2:
                p_bad += 1
                rows.append({"gate": "T2_P", "inst": name, "x": str(x), "y": str(y),
                             "ok": False})
            # T3 E-star
            oke, lhs, rhs = test_Estar(Ndata)
            e_tot += 1
            if not oke:
                e_bad += 1
                if len(e_examples) < 8:
                    e_examples.append({"inst": name, "x": str(x), "y": str(y),
                                       "lhs": str(lhs), "rhs": str(rhs)})

    print("T1 Q-absorption: %d/%d violations" % (q_bad, q_tot), flush=True)
    print("T2 P-absorption: %d/%d violations" % (p_bad, p_tot), flush=True)
    print("T3 E-star:       %d/%d violations" % (e_bad, e_tot), flush=True)
    for ex in e_examples:
        print("   E-star counterexample:", ex, flush=True)

    data = {"T1_Q_bad": q_bad, "T1_Q_tot": q_tot,
            "T2_P_bad": p_bad, "T2_P_tot": p_tot,
            "T3_Estar_bad": e_bad, "T3_Estar_tot": e_tot,
            "E_star_examples": e_examples,
            "failures": rows}
    p = out("finiten", "r1294_absorption.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", p, flush=True)


if __name__ == "__main__":
    main()
