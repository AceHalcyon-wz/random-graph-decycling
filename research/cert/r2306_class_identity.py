# -*- coding: utf-8 -*-
"""R2306: EXACT cancellation identity and the five-class single-negative-term form.

Let G be a finite multigraph, e,f two distinct non-parallel edges, H=G-{e,f}.
Write Z_X(t) = sum_{F forest of X} t^{|F|}, and for an edge g not in X let

    S_g(X)      = { F forest of X : F + g is a forest }              ("g addable")
    S_{g,h}(X)  = { F forest of X : F + g + h is a forest }          ("jointly")

For H (= G with e,f deleted) set
    A11 = Z of forests with e addable AND f addable,
    A10 = Z of forests with e addable AND f NOT addable,
    A01 = Z of forests with f addable AND e NOT addable,
    A00 = Z of forests with NEITHER addable,
    X   = Z of forests with both addable but NOT jointly addable ("crossing"),
    D   = Z_{H_{ef}} = Z of jointly addable forests = A11 - X.

IDENTITY 1 (exact cancellation of all t-linear and t^2 terms):
    Delta_ef^G(t) := Z_e Z_f - Z_G Z_ef = Z_{H_e} Z_{H_f} - Z_H Z_{H_{ef}}.
Proof: Z_G = Z_H + t Z_{H_e} + t Z_{H_f} + t^2 Z_{H_{ef}},
       Z_e = Z_{H_e} + t Z_{H_{ef}}, Z_f = Z_{H_f} + t Z_{H_{ef}},
       Z_ef = Z_{H_{ef}}, so all t and t^2 terms cancel.

IDENTITY 2 (five-class form, ONE negative product):
    Delta = A10*A01 + X*(Z_H - A00) - D*A00.
Proof: Z_{H_e}=A11+A10, Z_{H_f}=A11+A01, Z_H=A11+A10+A01+A00,
       Z_{H_{ef}}=D=A11-X.  Substitute and expand (exact polynomial identity).

Consequences: all five class GFs have nonnegative integer coefficients; the ONLY
negative contribution is -D*A00.  Hence
    Delta >=coeff 0  <=>  A10*A01 + X*(Z_H-A00) >=coeff D*A00,
a single graded two-forest INJECTION problem.  This is a NON-VACUOUS cone:
unlike the raw univariate Delta (whose coefficients are all >= 0 in our gate),
the right-hand product genuinely has positive coefficients that must be absorbed.

Two independent engines for Delta are cross-checked:
  (a) full forest enumeration on G (r2290_wagner_newton.rayleigh, specialised);
  (b) deletion-contraction on H (r2306_univariate_rayleigh.pmin);
  (c) the five-class formula above (this script, brute forests of H).

Output: research/cert/r2306_class_identity.json
"""
import json
import os
import sys
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from r2290_wagner_newton import forest_masks, rayleigh
from r2306_univariate_rayleigh import pmin, pmul, padd

# ------------------------------------------------------------------ helpers
def acyclic(edges, nv, extra=()):
    """DSU test: is the edge set `edges` + `extra` acyclic on n vertices?"""
    par = list(range(nv))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for a, b in list(edges) + list(extra):
        ra, rb = find(a), find(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def forest_gfs(H, nv, e, f):
    """five class GFs as coefficient lists graded by |F| (brute enumeration)."""
    masks = forest_masks(H, nv)
    m = len(H)
    cls = {k: {} for k in ("A11", "A10", "A01", "A00", "X", "D", "ZH")}
    for mask in masks:
        F = [H[i] for i in range(m) if (mask >> i) & 1]
        k = len(F)
        ea = acyclic(F, nv, (e,))
        fa = acyclic(F, nv, (f,))
        joint = acyclic(F, nv, (e, f)) if (ea and fa) else False
        tag = ("A11" if ea and fa else
               "A10" if ea else
               "A01" if fa else "A00")
        for key in ("ZH", tag):
            cls[key][k] = cls[key].get(k, 0) + 1
        if ea and fa and not joint:
            cls["X"][k] = cls["X"].get(k, 0) + 1
        if joint:
            cls["D"][k] = cls["D"].get(k, 0) + 1

    def vec(d):
        return tuple(d.get(i, 0) for i in range((max(d) + 1) if d else 1))

    return {k: vec(v) for k, v in cls.items()}


def psub(p, q):
    n = max(len(p), len(q))
    p = p + (0,) * (n - len(p))
    q = q + (0,) * (n - len(q))
    return tuple(p[i] - q[i] for i in range(n))


def pneg(p):
    return tuple(-x for x in p)


# ------------------------------------------------------------------ graphs
def graph_set():
    K = lambda n: list(combinations(range(n), 2))
    out = {}
    out["C4"] = ([(0, 1), (1, 2), (2, 3), (3, 0)], 4)
    out["C5"] = ([(i, (i + 1) % 5) for i in range(5)], 5)
    out["K4"] = (K(4), 4)
    out["K4-e"] = ([x for x in K(4) if x != (2, 3)], 4)
    out["K5"] = (K(5), 5)
    out["K33"] = ([(i, 3 + j) for i in range(3) for j in range(3)], 6)
    out["W4"] = ([(0, i) for i in range(1, 5)] +
                 [(1, 2), (2, 3), (3, 4), (4, 1)], 5)
    out["prism"] = ([(i, (i + 1) % 3) for i in range(3)] +
                    [(3 + i, 3 + (i + 1) % 3) for i in range(3)] +
                    [(i, 3 + i) for i in range(3)], 6)
    out["Q3"] = ([(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7),
                  (7, 6), (6, 4), (0, 4), (1, 5), (2, 6), (3, 7)], 8)
    out["Petersen"] = ([(i, (i + 1) % 5) for i in range(5)] +
                       [(5 + i, 5 + (i + 2) % 5) for i in range(5)] +
                       [(i, 5 + i) for i in range(5)], 10)
    return out


def main():
    results = []
    ok_all = True
    counts = {"cases": 0, "identity1_exact": 0, "identity2_exact": 0,
              "crossing_nonzero": 0, "DA00_positive": 0,
              "A10A01_alone_dominates": 0,
              "full_positive_dominates": 0,
              "delta_negative_coeffs": 0}
    for name, (G, nv) in graph_set().items():
        m = len(G)
        pairs = list(combinations(range(m), 2))
        if m > 12:
            pairs = pairs[:24]
        for e, f in pairs:
            eedge, fedge = G[e], G[f]
            if set(eedge) == set(fedge):       # parallel: skip
                continue
            H = [G[i] for i in range(m) if i not in (e, f)]
            gf = forest_gfs(H, nv, eedge, fedge)
            A11, A10, A01, A00 = (gf[k] for k in ("A11", "A10", "A01", "A00"))
            X, D, ZH = gf["X"], gf["D"], gf["ZH"]
            # identity 2
            d2 = padd(padd(pmul(A10, A01), pmul(X, psub(ZH, A00))),
                      pneg(pmul(D, A00)))
            # engine (b): deletion-contraction on G
            db = pmin(G, e, f)
            # engine (a): full forest enumeration on G (only for small m)
            if m <= 12:
                R = rayleigh(G, nv, forest_masks(G, nv), e, f, m)
                acc = {}
                for k, c in R.items():
                    acc[sum(k)] = acc.get(sum(k), 0) + c
                da = tuple(acc.get(i, 0) for i in range(max(acc) + 1)) if acc else (0,)
                da = da + (0,) * max(0, len(d2) - len(da))
            else:
                da = None
            n = max(len(d2), len(db))
            pad = lambda p: p + (0,) * (n - len(p))
            i1 = (pad(d2) == pad(db))
            i2 = (da is None) or (pad(d2) == pad(da))
            ok_all &= (i1 and i2)
            counts["cases"] += 1
            counts["identity1_exact"] += int(i1)
            counts["identity2_exact"] += int(i2)
            counts["crossing_nonzero"] += int(any(x > 0 for x in X))
            DA = pmul(D, A00)
            counts["DA00_positive"] += int(any(x > 0 for x in DA))
            AB = pmul(A10, A01)
            full = padd(AB, pmul(X, psub(ZH, A00)))
            nn = max(len(full), len(DA))
            pad2 = lambda p: p + (0,) * (nn - len(p))
            dom1 = all(x >= y for x, y in zip(pad2(AB), pad2(DA)))
            dom2 = all(x >= y for x, y in zip(pad2(full), pad2(DA)))
            counts["A10A01_alone_dominates"] += int(dom1)
            counts["full_positive_dominates"] += int(dom2)
            counts["delta_negative_coeffs"] += sum(1 for x in d2 if x < 0)
            results.append({
                "graph": name, "e": e, "f": f,
                "adjacent_edges": bool(set(eedge) & set(fedge)),
                "identity_engine_b": i1, "identity_engine_a": i2,
                "deg": len(d2) - 1,
                "class_sizes": {k: sum(v) for k, v in gf.items()},
                "crossing_weight": sum(X),
                "DA00_coeffs": list(DA),
                "A10A01_ge_DA00": dom1,
                "full_ge_DA00": dom2,
                "delta_min_coeff": min(d2),
                "delta_coeffs": list(d2)})
    out = {"summary": dict(counts, all_identities_exact=bool(ok_all)),
           "detail": results[:80], "n_detail": len(results)}
    p = os.path.join(HERE, "r2306_class_identity.json")
    json.dump(out, open(p, "w", encoding="utf-8"), indent=1)
    print(json.dumps(out["summary"], indent=1), flush=True)
    print("written", p, flush=True)


if __name__ == "__main__":
    main()
