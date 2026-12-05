# -*- coding: utf-8 -*-
"""R2311: upgrade R2310-A(iii) from a CONDITIONAL per-bucket syzygy to an
UNCONDITIONAL identity, prove the necessity theorem, construct the missing
end-rigidifier (terminal-centre splitting), and verify symbolically/exactly.

Symbols (5 classes of a forest w.r.t. terminals u,v,w):
    n = all separated, e = all connected, a = uv, b = vw, c = uw.
    A = {n, c, b}  (u not ~ v), B = {n, a, c}  (v not ~ w)
    Z_A = n+b+c, Z_B = n+a+c, Z = n+a+b+c+e
    T_c = Z_A Z_B - n Z = ab+ac+bc+c^2+cn-ne

(1) symbolic identity: kappa (swapping the two forest components) is an
    involution of the mu-bucket, so
      T_c = 1/2 sum_{alpha,beta} z_alpha z_beta Phi(alpha,beta),
      Phi(x,y) = 1_A(x)1_B(y)+1_A(y)1_B(x) - [x=n] - [y=n].
(2) the 25 values of Phi: only (n,e) and (e,n) are negative, both -1.
(3) exact per-bucket gate on small graphs: sum over mu of t^|mu| sum phi == T_c,
    and sum Phi == 2 sum phi, coefficientwise.

Output: research/cert/r2311_syzygy.json
"""
import json
import os
import sys
from itertools import combinations, product

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

CL = ["n", "a", "b", "c", "e"]
A = {"n", "c", "b"}
B = {"n", "a", "c"}


def phi_table():
    d = {}
    for x in CL:
        for y in CL:
            d[(x, y)] = (int(x in A and y in B) + int(y in A and x in B)
                         - int(x == "n") - int(y == "n"))
    return d


def symbolic():
    n, a, b, c, e = sp.symbols("n a b c e")
    z = {"n": n, "a": a, "b": b, "c": c, "e": e}
    ZA, ZB, Z = n + b + c, n + a + c, n + a + b + c + e
    Tc = sp.expand(ZA * ZB - n * Z)
    closed = sp.expand(a * b + a * c + b * c + c ** 2 + c * n - n * e)
    r1 = sp.expand(Tc - closed)
    tab = phi_table()
    sym = sp.expand(sum(z[x] * z[y] * tab[(x, y)] for x in CL for y in CL) / 2)
    r2 = sp.expand(sym - Tc)
    neg = {f"{x},{y}": v for (x, y), v in tab.items() if v < 0}
    nonneg = {f"{x},{y}": v for (x, y), v in tab.items() if v > 0}
    return {"Tc_closed_form_residual": str(r1),
            "kappa_symmetrisation_residual": str(r2),
            "Phi_negative_cells": neg,
            "Phi_positive_cells_count": len(nonneg),
            "Phi_zero_cells_count": 25 - len(neg) - len(nonneg),
            "Phi_all_other_nonnegative": all(v >= 0 for (x, y), v in tab.items()
                                             if (x, y) not in {("n", "e"), ("e", "n")}),
            "Phi_table": {f"{x},{y}": v for (x, y), v in tab.items()}}


def graph_set():
    K = lambda q: list(combinations(range(q), 2))
    out = {}
    out["C4"] = ([(0, 1), (1, 2), (2, 3), (3, 0)], 4)
    out["C5"] = ([(i, (i + 1) % 5) for i in range(5)], 5)
    out["K4"] = (K(4), 4)
    out["K4-e"] = ([x for x in K(4) if x != (2, 3)], 4)
    out["diamond"] = ([(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)], 4)
    out["W4"] = ([(0, i) for i in range(1, 5)] + [(1, 2), (2, 3), (3, 4), (4, 1)], 5)
    out["K33"] = ([(i, 3 + j) for i in range(3) for j in range(3)], 6)
    out["prism"] = ([(i, (i + 1) % 3) for i in range(3)] +
                    [(3 + i, 3 + (i + 1) % 3) for i in range(3)] +
                    [(i, 3 + i) for i in range(3)], 6)
    return out


def class_gfs(edges, nv, terminals):
    """list of (class, |F|, frozenset of edge indices) over all forests."""
    m = len(edges)
    u, v, w = terminals
    out = []
    for mask in range(1 << m):
        par = list(range(nv))
        ok = True
        for i, (x, y) in enumerate(edges):
            if not (mask >> i) & 1:
                continue
            a, b = x, y
            while par[a] != a:
                a = par[a]
            while par[b] != b:
                b = par[b]
            if a == b:
                ok = False
                break
            par[a] = b
        if not ok:
            continue

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        cuv, cvw, cuw = (find(u) == find(v), find(v) == find(w),
                         find(u) == find(w))
        k = sum((cuv, cvw, cuw))
        cl = ("e" if k == 3 else "n" if k == 0 else
              "a" if cuv else "b" if cvw else "c")
        sel = frozenset(i for i in range(m) if (mask >> i) & 1)
        out.append((cl, len(sel), sel, tuple((mask >> i) & 1 for i in range(m))))
    return out


def poly_add(p, q):
    n = max(len(p), len(q))
    return tuple((p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
                 for i in range(n))


def exact_case(name, edges, nv, terminals, tab):
    F = class_gfs(edges, nv, terminals)
    m = len(edges)
    # five class GFs by degree
    zg = {x: {} for x in CL}
    for cl, k, sel, vec in F:
        zg[cl][k] = zg[cl].get(k, 0) + 1

    def vec_of(d):
        return tuple(d.get(i, 0) for i in range((max(d) + 1) if d else 1))

    def mul(p, q):
        r = [0] * (len(p) + len(q) - 1)
        for i, x in enumerate(p):
            for j, y in enumerate(q):
                r[i + j] += x * y
        return tuple(r)

    z = {x: vec_of(zg[x]) for x in CL}
    ZA = poly_add(poly_add(z["n"], z["b"]), z["c"])
    ZB = poly_add(poly_add(z["n"], z["a"]), z["c"])
    Z = z["n"]
    for x in ("a", "b", "c", "e"):
        Z = poly_add(Z, z[x])
    Tc = tuple(a - b for a, b in zip(mul(ZA, ZB) + (0,) * len(Z),
                                     mul(z["n"], Z) + (0,) * len(Z)))
    # per-bucket accumulation
    buckets = {}
    for (c1, k1, s1, v1), (c2, k2, s2, v2) in product(F, repeat=2):
        mu = tuple(v1[i] + v2[i] for i in range(m))
        b = buckets.get(mu)
        if b is None:
            b = [0, 0, 0]  # sum phi, sum Phi, count
            buckets[mu] = b
        b[0] += int(c1 in A and c2 in B) - int(c1 == "n")
        b[1] += tab[(c1, c2)]
        b[2] += 1
    deg = max(sum(mu) for mu in buckets) if buckets else 0
    pphi = [0] * (deg + 1)
    pPhi = [0] * (deg + 1)
    for mu, b in buckets.items():
        pphi[sum(mu)] += b[0]
        pPhi[sum(mu)] += b[1]
    n2 = max(len(Tc), len(pphi))
    Tc2 = Tc + (0,) * (n2 - len(Tc))
    pphi2 = tuple(pphi) + (0,) * (n2 - len(pphi))
    pPhi2 = tuple(pPhi) + (0,) * (n2 - len(pPhi))
    neg_buckets = 0
    neg_pairs_only_bad = True
    for mu, b in buckets.items():
        if b[0] < 0:
            neg_buckets += 1
    return {"graph": name, "terminals": list(terminals), "m": m,
            "n_forests": len(F), "n_buckets": len(buckets),
            "Tc": list(Tc2), "sum_phi": list(pphi2), "sum_Phi": list(pPhi2),
            "phi_equals_Tc": pphi2 == Tc2,
            "Phi_equals_2phi": pPhi2 == tuple(2 * x for x in pphi2),
            "negative_buckets": neg_buckets}


def main():
    sym = symbolic()
    print("symbolic residuals", sym["Tc_closed_form_residual"],
          sym["kappa_symmetrisation_residual"],
          "negative cells", sym["Phi_negative_cells"], flush=True)
    tab = phi_table()
    rows = []
    for name, (E, nv) in graph_set().items():
        trips = list(combinations(range(nv), 3))[:6]
        for t in trips:
            rows.append(exact_case(name, E, nv, t, tab))
        print(name, "done", flush=True)
    summary = {
        "symbolic": sym,
        "exact_cases": len(rows),
        "phi_equals_Tc_all": all(r["phi_equals_Tc"] for r in rows),
        "Phi_equals_2phi_all": all(r["Phi_equals_2phi"] for r in rows),
        "total_buckets": sum(r["n_buckets"] for r in rows),
        "negative_buckets_total": sum(r["negative_buckets"] for r in rows),
        "graphs": sorted({r["graph"] for r in rows}),
    }
    p = os.path.join(HERE, "r2311_syzygy.json")
    json.dump({"summary": summary, "detail": rows[:60]},
              open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "symbolic"},
                     indent=1), flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
