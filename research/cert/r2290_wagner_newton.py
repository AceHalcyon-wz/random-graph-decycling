"""R2290: Wagner-type SOS feasibility gate for the arboreal-gas Rayleigh difference.

Object (exact, multivariate, integer coefficients):
    Z_G(w) = sum_{F forest of G} prod_{e in F} w_e
    R_ef   = (d_e Z)(d_f Z) - Z (d_e d_f Z)
Wagner (arXiv:2610.00549 Conj. 1.3) asks for
    R_ef = sum_i w^{alpha_i} Q_i(w)^2,  Q_i polynomials with real coefficients.
Lemma (initial form / Newton vertex): if P = sum_i mu_i Q_i^2 with every mu_i
having nonnegative coefficients, then no monomial of P whose exponent is a
vertex of New(P) can have a negative coefficient.  Hence a negative monomial
at a Newton vertex is a COUNTEREXAMPLE to Wagner's conjecture.

This script computes R_ef exactly for a gate of graphs and edge pairs, and tests
every negative monomial for Newton-vertex membership (float LP + exact rational
witness).  Output JSON: research/cert/r2290_wagner_newton.json
"""
import json
import os
import sys
from fractions import Fraction
from itertools import combinations

import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))


def forest_masks(edges, nv):
    """all acyclic edge subsets, as bit masks (self-loops are never in a forest)."""
    m = len(edges)
    out = []
    parent = list(range(nv))
    for mask in range(1 << m):
        ok = True
        for j in range(nv):
            parent[j] = j
        for i, (u, v) in enumerate(edges):
            if not (mask >> i) & 1:
                continue
            if u == v:
                ok = False
                break
            a, b = u, v
            while parent[a] != a:
                a = parent[a]
            while parent[b] != b:
                b = parent[b]
            if a == b:
                ok = False
                break
            parent[a] = b
        if ok:
            out.append(mask)
    return out


def poly_mul(p, q, m):
    r = {}
    for a, ca in p.items():
        for b, cb in q.items():
            key = tuple(a[i] + b[i] for i in range(m))
            r[key] = r.get(key, 0) + ca * cb
    return {k: v for k, v in r.items() if v}


def rayleigh(edges, nv, masks, e, f, m):
    """R_ef as dict: exponent tuple in {0,1,2}^m -> integer coefficient."""
    be, bf = 1 << e, 1 << f
    Z, de, df, def_ = {}, {}, {}, {}
    for mask in masks:
        has_e = bool(mask & be)
        has_f = bool(mask & bf)
        exp = tuple((mask >> i) & 1 for i in range(m))
        Z[exp] = Z.get(exp, 0) + 1
        if has_e:
            k = list(exp)
            k[e] = 0
            de[tuple(k)] = de.get(tuple(k), 0) + 1
        if has_f:
            k = list(exp)
            k[f] = 0
            df[tuple(k)] = df.get(tuple(k), 0) + 1
        if has_e and has_f:
            k = list(exp)
            k[e] = 0
            k[f] = 0
            def_[tuple(k)] = def_.get(tuple(k), 0) + 1
    r = poly_mul(de, df, m)
    s = poly_mul(Z, def_, m)
    for k, v in s.items():
        r[k] = r.get(k, 0) - v
    return {k: v for k, v in r.items() if v}


def is_newton_vertex(alpha, support, m, tol=1e-7):
    """True iff alpha is a vertex of conv(support); also returns an exact integer witness."""
    others = [b for b in support if b != alpha]
    if not others:
        return True, (tuple([0] * m), 1)
    A = []
    for b in others:
        A.append([-(alpha[i] - b[i]) for i in range(m)] + [1])  # -(w.(a-b)) + t <= 0
    Aub = np.array(A, dtype=float)
    bub = np.zeros(len(A))
    bounds = [(-1.0, 1.0)] * m + [(0.0, 1.0)]
    c = np.zeros(m + 1)
    c[-1] = -1.0
    res = linprog(c, A_ub=Aub, b_ub=bub, bounds=bounds, method="highs")
    if not res.success or res.x[-1] <= tol:
        return False, None
    # exact rational witness: round the LP weight vector to a small denominator
    w = res.x[:m]
    for D in (4, 8, 16, 32, 64, 128, 256, 512):
        cand = tuple(int(round(x * D)) for x in w)
        vals = [sum(cand[i] * (alpha[i] - b[i]) for i in range(m)) for b in others]
        if min(vals) >= 1:
            return True, (cand, D)
    return True, None  # float-certified vertex, no small integer witness found


def graph_key(edges):
    return tuple(sorted(tuple(sorted(e)) for e in edges))


def simple_graphs(n):
    all_e = list(combinations(range(n), 2))
    for mask in range(1 << len(all_e)):
        yield [all_e[i] for i in range(len(all_e)) if (mask >> i) & 1]


def named_graphs():
    K = lambda n: list(combinations(range(n), 2))
    out = {}
    out["K4"] = (K(4), 4)
    out["K5"] = (K(5), 5)
    out["K6"] = (K(6), 6)
    out["K33"] = ([(i, 3 + j) for i in range(3) for j in range(3)], 6)
    out["W4"] = ([(0, i) for i in range(1, 5)] + [(1, 2), (2, 3), (3, 4), (4, 1)], 5)
    out["W5"] = ([(0, i) for i in range(1, 6)] + [(i, i + 1) for i in range(1, 5)] + [(5, 1)], 6)
    out["W6"] = ([(0, i) for i in range(1, 7)] + [(i, i + 1) for i in range(1, 6)] + [(6, 1)], 7)
    out["prism"] = ([(i, (i + 1) % 3) for i in range(3)] +
                    [(3 + i, 3 + (i + 1) % 3) for i in range(3)] +
                    [(i, 3 + i) for i in range(3)], 6)
    out["Q3"] = ([], 8)
    q3 = [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4),
          (0, 4), (1, 5), (2, 6), (3, 7)]
    out["Q3"] = (q3, 8)
    out["octa"] = ([(i, j) for i in range(6) for j in range(i + 1, 6)
                    if (i, j) not in {(0, 3), (1, 4), (2, 5)}], 6)
    pet = ([(i, (i + 1) % 5) for i in range(5)] +
           [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
           [(i, 5 + i) for i in range(5)])
    out["Petersen"] = (pet, 10)
    out["K4+e"] = (K(4) + [(0, 4), (1, 4)], 5)
    out["diamond"] = ([(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], 4)
    return out


def process(name, edges, nv, max_edges=15, limit_pairs=None):
    m = len(edges)
    if m > max_edges:
        return None
    masks = forest_masks(edges, nv)
    records = []
    pairs = list(combinations(range(m), 2))
    if limit_pairs:
        pairs = pairs[:limit_pairs]
    for e, f in pairs:
        r = rayleigh(edges, nv, masks, e, f, m)
        neg = {k: v for k, v in r.items() if v < 0}
        if not neg:
            continue
        sup = list(r.keys())
        verts = []
        for alpha in neg:
            ok, wit = is_newton_vertex(alpha, sup, m)
            if ok:
                verts.append({"alpha": list(alpha), "coeff": neg[alpha],
                              "witness": list(wit[0]) if wit else None,
                              "den": wit[1] if wit else None})
        records.append({"e": e, "f": f, "nterms": len(r), "nneg": len(neg),
                        "vertex_neg": verts,
                        "neg_sample": [[list(k), v] for k, v in list(neg.items())[:4]]})
    return {"name": name, "n": nv, "m": m, "nforests": len(masks),
            "pairs": len(pairs), "pairs_with_neg": len(records),
            "vertex_neg_total": sum(len(x["vertex_neg"]) for x in records),
            "records": records[:12]}


def main():
    results = {"gate": [], "summary": {}}
    todo = []
    for n in (4, 5):
        for idx, edges in enumerate(simple_graphs(n)):
            m = len(edges)
            if m > 10 or m < 2:
                continue
            todo.append((f"G{n}_{idx}", [tuple(e) for e in edges], n))
    for name, (edges, nv) in named_graphs().items():
        todo.append((name, edges, nv))
    print("graphs in gate:", len(todo), flush=True)
    for i, (name, edges, nv) in enumerate(todo):
        rec = process(name, edges, nv)
        if rec is not None:
            results["gate"].append(rec)
        if i % 200 == 0:
            print("done", i, flush=True)
    tot_pairs = sum(g["pairs"] for g in results["gate"])
    tot_negpairs = sum(g["pairs_with_neg"] for g in results["gate"])
    tot_vneg = sum(g["vertex_neg_total"] for g in results["gate"])
    culprits = [{"name": g["name"], "v": g["vertex_neg_total"]} for g in results["gate"] if g["vertex_neg_total"]]
    results["summary"] = {"graphs": len(results["gate"]), "pairs": tot_pairs,
                          "pairs_with_negative_monomials": tot_negpairs,
                          "negative_monomials_at_newton_vertices": tot_vneg,
                          "culprits": culprits[:20]}
    out = os.path.join(HERE, "r2290_wagner_newton.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(results, fh, ensure_ascii=False, indent=1)
    print(json.dumps(results["summary"], ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
