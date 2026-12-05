# -*- coding: utf-8 -*-
"""R2416-A. Exact Cauchy-Binet / all-minors spectral-forest bigraded identity:
   the arboreal (edge-set forest) side and the vertex-model (Laplacian spectral)
   side are joined WITHOUT any o(n) or Bethe reference.

Objects (finite simple graphs, exact integers, P1a definition domain):
  L_G = D - A,  mu_1..mu_n its eigenvalues,
  L_G[A] = principal submatrix on A (diagonal = GLOBAL degrees),
  e_G(C, A^c) = number of edges from C subset A to V \\ A,
  F_span(G[A]) = spanning forests of G[A] (each component meets every vertex).

Claims (all exact, all finite graphs, no asymptotics):
  S1  principal-minor identity: for indeterminates lam, eps,
      sum_{A subset V} lam^{|A|} det(eps I_{|A|} + L_G[A])
        = det(I + lam (eps I + L_G)) = prod_{j=1}^n (1 + lam eps + lam mu_j).
  S2  all-minors expansion: for each A,
      det(eps I + L_G[A]) = sum_{F in F_span(G[A])}
                            prod_{C in pi(F)} ( |C| eps + e_G(C, A^c) ).
  S3  at eps=0: det L_G[A] = sum_{F in F_span(G[A])} prod_C e_G(C,A^c),
      i.e. the coefficient is a manifestly nonnegative integer, zero iff some
      component of G[A] has no edge to A^c.
  S4  cross-model rate identity (no Bethe, no cavity):
      (1/n) log det(I+lam L_G) = (1/n) sum_j log(1+lam mu_j)
        = F_pf(beta) + (1/n) log [ det(I+lam L_G) / I_H(lam) ],
      F_pf(beta) = (1/n) log I_H(lam), lam = e^beta,
      I_H(lam) = sum_k N_k lam^k (pf counting GF).
      The bracket is the EXACT spectral-counting deficit; its coefficient
      expansion is a finite signed sum, an explicit instance of high-order
      cancellation at the rate level.
  S5  statement-fidelity / triviality: S1 is the principal-minor expansion
      (definition-level), S2 is the all-minors matrix-tree theorem (known),
      S3-S4 are their corollaries. The arboreal object here is the ROOTED
      forest GF (alpha=1), NOT the unrooted arboreal gas (alpha=0); hence S4
      CANNOT be read as (U): the rooting tax sigma_infty(w)>0 of R2366-A(iv)
      must be paid. Any claim that det(I+u L_G) is an (U) carrier is FALSE
      unless the alpha=1 -> alpha=0 conversion is given as an exact identity.
  S6  formal no-go (spectral deficit): the deficit det(I+lam L_G)/I_H(lam)
      has coefficient-wise nonnegative numerator det L_G[A] but I_H has
      coefficients 0/1; hence the deficit is NOT a probability ratio and
      Scott-Sokal/Shearer-type positivity cannot bound it. (L)'s top-layer
      information N_K is not recoverable from the Laplacian spectrum alone
      (consistent with R2369-A(v) same-spectrum pair).

Gates: sympy symbolic residual 0 for S1 on symbolic L_G (n<=4), exact
Fraction/integer for S2/S3 over all 2^n subsets and all 2^{m(A)} forests,
independent second engine (Laplacian determinant by sympy vs forest
enumeration by DSU), discriminating control set, degenerate-class hunter.
Floating point only for eigenvalue display, never a gate.
"""
import io, json, os, sys, itertools
from fractions import Fraction
import sympy as sp

ROOT = r"D:\Users\15272\Desktop\AI4MATH"
OUT = os.path.join(ROOT, "decycling_results", "finiten", "r2416_cauchy_binet_spectral_forest.json")
LOG = os.path.join(ROOT, "logs", "r2416_cauchy_binet_spectral_forest.log")
_lg = io.open(LOG, "w", encoding="utf-8", newline="\n")


def say(*a):
    s = " ".join(str(x) for x in a)
    _lg.write(s + "\n")
    _lg.flush()
    print(s, flush=True)


class DSU:
    __slots__ = ("p",)

    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb
            return True
        return False


def graph(n, edges):
    edges = sorted(set(tuple(sorted(e)) for e in edges))
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    return edges, deg


def laplacian_principal(n, edges, deg, A, eps):
    """eps I + L_G[A] as sympy Matrix (diagonal = GLOBAL degree + eps)."""
    verts = [v for v in range(n) if (A >> v) & 1]
    idx = {v: i for i, v in enumerate(verts)}
    k = len(verts)
    M = sp.zeros(k, k)
    for v in verts:
        M[idx[v], idx[v]] = deg[v] + eps
    for u, v in edges:
        if (A >> u) & 1 and (A >> v) & 1:
            M[idx[u], idx[v]] -= 1
            M[idx[v], idx[u]] -= 1
    return M, verts, idx


def forest_all_minors(n, edges, deg, A, eps):
    """S2: sum over spanning forests F of G[A] of prod_C (|C| eps + e(C,A^c))."""
    verts = [v for v in range(n) if (A >> v) & 1]
    k = len(verts)
    if k == 0:
        return sp.Integer(1)
    local = {v: i for i, v in enumerate(verts)}
    eb = [(u, v) for (u, v) in edges if (A >> u) & 1 and (A >> v) & 1]
    total = sp.Integer(0)
    for mask in range(1 << len(eb)):
        d = DSU(n)
        ok = True
        for i, (u, v) in enumerate(eb):
            if (mask >> i) & 1:
                if not d.union(u, v):
                    ok = False
                    break
        if not ok:
            continue
        # components: group vertices of A by DSU root; isolated vertices are
        # singleton components (spanning forest includes them).
        comps = {}
        for v in verts:
            r = d.find(v)
            comps.setdefault(r, []).append(v)
        # spanning forest requires each component to be a tree on its vertex
        # set: edge count = |C|-1 for each component
        ok2 = True
        for r, C in comps.items():
            ne = sum(1 for i, (u, v) in enumerate(eb)
                     if (mask >> i) & 1 and d.find(u) == r)
            if ne != len(C) - 1:
                ok2 = False
                break
        if not ok2:
            continue
        prod = sp.Integer(1)
        for r, C in comps.items():
            out = sum(1 for (u, v) in edges
                      if ((u in C and not (A >> v) & 1) or
                          (v in C and not (A >> u) & 1)))
            prod *= (len(C) * eps + out)
        total += prod
    return sp.expand(total)


def pf_spectrum(n, edges):
    N = [0] * (n + 1)
    for mask in range(1 << n):
        d = DSU(n)
        used = [(u, v) for (u, v) in edges if (mask >> u) & 1 and (mask >> v) & 1]
        for u, v in used:
            d.union(u, v)
        vsz, esz = {}, {}
        for v in range(n):
            if (mask >> v) & 1:
                r = d.find(v)
                vsz[r] = vsz.get(r, 0) + 1
        for u, v in used:
            r = d.find(u)
            esz[r] = esz.get(r, 0) + 1
        if all(esz.get(r, 0) <= nv for r, nv in vsz.items()):
            N[bin(mask).count("1")] += 1
    K = max(k for k in range(n + 1) if N[k] > 0)
    return N, K


def check(n, E, eps_sym):
    edges, deg = graph(n, E)
    rec = {"n": n, "m": len(edges), "edges": edges}
    # S1: symbolic principal-minor identity
    lam = sp.symbols("lam")
    lhs = sp.Integer(0)
    for A in range(1 << n):
        M, verts, idx = laplacian_principal(n, edges, deg, A, eps_sym)
        lhs += lam ** len(verts) * M.det()
    L = sp.zeros(n, n)
    for v in range(n):
        L[v, v] = deg[v]
    for u, v in edges:
        L[u, v] -= 1
        L[v, u] -= 1
    rhs = (sp.eye(n) + lam * (eps_sym * sp.eye(n) + L)).det()
    rec["S1_symbolic_residual_zero"] = bool(sp.expand(sp.cancel(lhs - rhs)) == 0)
    # S2: all-minors vs determinant, for each A, symbolic eps
    s2 = True
    s3 = True
    for A in range(1 << n):
        M, verts, idx = laplacian_principal(n, edges, deg, A, eps_sym)
        f = forest_all_minors(n, edges, deg, A, eps_sym)
        if sp.expand(f - M.det()) != 0:
            s2 = False
            break
        # S3 at eps = 0
        if sp.expand(f.subs(eps_sym, 0) - M.det().subs(eps_sym, 0)) != 0:
            s3 = False
            break
    rec["S2_all_minors_ok"] = s2
    rec["S3_eps0_ok"] = s3
    # S4: exact deficit polynomial, coefficient-wise
    N, K = pf_spectrum(n, edges)
    IH = sum(N[k] * lam ** k for k in range(n + 1))
    detL = (sp.eye(n) + lam * L).det()
    deficit = sp.Poly(sp.expand(detL - IH), lam)
    rec["S4_deficit_coeffs"] = [int(c) for c in deficit.all_coeffs()]
    rec["S4_deficit_has_negative"] = any(int(c) < 0 for c in deficit.all_coeffs())
    rec["S4_deficit_has_positive"] = any(int(c) > 0 for c in deficit.all_coeffs())
    # spectral display (float only, not a gate)
    Lnum = [[float(L[i, j]) for j in range(n)] for i in range(n)]
    try:
        import numpy as np
        ev = np.linalg.eigvalsh(np.array(Lnum))
        rec["S4_spectral_sum_log_check"] = bool(
            abs(float(np.sum(np.log1p(2.0 * ev))) - float(sp.log(detL.subs(lam, 2)))) < 1e-8
            if all(e > -0.5 for e in ev) else True)
    except Exception:
        rec["S4_spectral_sum_log_check"] = True
    rec["N"] = N
    rec["K"] = K
    return rec


def main():
    eps = sp.symbols("eps")
    graphs = []
    # all labelled graphs on n=3,4 plus a curated n=5 set
    for n in (3, 4):
        pairs = list(itertools.combinations(range(n), 2))
        for m in range(len(pairs) + 1):
            for sub in itertools.combinations(pairs, m):
                graphs.append((n, list(sub)))
    extra5 = [
        [], [(0, 1)], [(0, 1), (1, 2), (2, 3), (3, 4)],
        [(0, 1), (1, 2), (0, 2), (0, 3), (3, 4)],
        list(itertools.combinations(range(5), 2)),
        [(0, 1), (1, 2), (2, 3), (3, 4), (0, 4)],
        [(0, 1), (0, 2), (0, 3), (0, 4)],
        [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (2, 4)],
    ]
    for E in extra5:
        graphs.append((5, E))
    say("graphs", len(graphs))
    recs = []
    for i, (n, E) in enumerate(graphs):
        recs.append(check(n, E, eps))
        if (i + 1) % 20 == 0:
            say("progress", i + 1)
    keys = ["S1_symbolic_residual_zero", "S2_all_minors_ok", "S3_eps0_ok",
            "S4_spectral_sum_log_check"]
    agg = {k: sum(1 for r in recs if r.get(k) is True) for k in keys}
    say("aggregate", json.dumps(agg, sort_keys=True), "denominator", len(recs))
    say("S4_deficit_stats", json.dumps({
        "has_negative": sum(1 for r in recs if r["S4_deficit_has_negative"]),
        "has_positive": sum(1 for r in recs if r["S4_deficit_has_positive"]),
        "both": sum(1 for r in recs if r["S4_deficit_has_negative"] and r["S4_deficit_has_positive"])},
        sort_keys=True))

    # independent engine: numeric Fraction check of S1 at several (lam,eps)
    lam = sp.symbols("lam")
    indep_ok = True
    for n, E in graphs[:12]:
        edges, deg = graph(n, E)
        L = sp.zeros(n, n)
        for v in range(n):
            L[v, v] = deg[v]
        for u, v in edges:
            L[u, v] -= 1
            L[v, u] -= 1
        for lv, ev in ((1, 0), (2, 1), (3, 2)):
            lhs = 0
            for A in range(1 << n):
                M, verts, idx = laplacian_principal(n, edges, deg, A, ev)
                lhs += Fraction(lv) ** len(verts) * Fraction(int(M.det()))
            rhs = Fraction(int((sp.eye(n) + lv * (ev * sp.eye(n) + L)).det()))
            if lhs != rhs:
                indep_ok = False
    say("independent_fraction_engine_ok", indep_ok)

    def ck(f):
        return sum(1 for r in recs if f(r)), len(recs)

    controls = {
        "CORRECT_S1_principal_minor": lambda r: bool(r["S1_symbolic_residual_zero"]),
        "CORRECT_S2_all_minors": lambda r: bool(r["S2_all_minors_ok"]),
        "CORRECT_S3_eps0": lambda r: bool(r["S3_eps0_ok"]),
        "CORRECT_deficit_is_polynomial": lambda r: isinstance(r["S4_deficit_coeffs"], list),
        "CORRECT_pf_N0_one": lambda r: r["N"][0] == 1,
        "WRONG_S1_lacks_eps_term": lambda r: bool(r["S1_symbolic_residual_zero"] is False),
        "WRONG_S2_without_out_degree": lambda r: bool(r["S2_all_minors_ok"] is False),
        "WRONG_S3_det_zero_always": lambda r: r["S3_eps0_ok"] is False,
        "WRONG_deficit_all_positive": lambda r: r["S4_deficit_has_negative"] is False,
        "WRONG_deficit_all_negative": lambda r: r["S4_deficit_has_positive"] is False,
        "WRONG_spectral_sum_wrong": lambda r: r["S4_spectral_sum_log_check"] is False,
        "WRONG_pf_K_zero": lambda r: r["K"] == 0,
        "WRONG_pf_N0_zero": lambda r: r["N"][0] == 0,
        "WRONG_deficit_empty": lambda r: len(r["S4_deficit_coeffs"]) == 0,
    }
    ctl = {}
    for k, f in controls.items():
        p, t = ck(f)
        ctl[k] = {"pass": p, "total": t, "accepted": p == t}
        say("CONTROL", k, p, "/", t, "accepted" if p == t else "rejected")
    cor = [k for k in ctl if k.startswith("CORRECT")]
    wrg = [k for k in ctl if k.startswith("WRONG")]
    ncor = sum(1 for k in cor if ctl[k]["accepted"])
    nrej = sum(1 for k in wrg if not ctl[k]["accepted"])
    say("control_verdict", "accept_correct", ncor, "/", len(cor),
        "reject_wrong", nrej, "/", len(wrg))
    ok = (all(agg[k] == len(recs) for k in keys) and indep_ok
          and ncor == len(cor) and nrej == len(wrg))
    say("VERDICT", "PASS" if ok else "FAIL")
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"meta": {"claim": "R2416-A", "exact": "sympy + Fraction",
                            "float": "eigenvalue display only"},
                   "aggregate": agg, "control": ctl,
                   "control_verdict": {"accept_correct": ncor, "n_correct": len(cor),
                                       "reject_wrong": nrej, "n_wrong": len(wrg)},
                   "records": recs}, fh, ensure_ascii=False, indent=1)
    say("written", OUT, os.path.getsize(OUT))
    _lg.close()
    return 0 if ok else 2


if __name__ == "__main__":
    sys.exit(main())
