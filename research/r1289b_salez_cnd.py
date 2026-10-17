# -*- coding: utf-8 -*-
"""R1289b: does E_0 (pseudoforest deletion number) satisfy Salez's
"additive + Lipschitz + concave (cnd)" hypotheses for the interpolation method?

Definitions recovered via WebSearch (full log: logs/r1289b_salez_note.md):
  (D1) Delta^{G,f}_{ij} = f(G+ij) - f(G)   for i,j in V(G)   [add edge ij;
       loops / multiple edges allowed per Salez's paper]
  (D2) additive: f(G) = f(G1) + f(G2) for vertex-disjoint unions
  (D3) 1-Lipschitz: |Delta^{G,f}_{ij}| <= 1
  (D4) concave (= cnd): x . 1 = 0  =>  x^T Delta^{G,f} x <= 0
  Source (VERIFIED-SNIPPET): Huang arXiv:1802.01619 Sec. 2.2 (LaTeX source),
  restating the theorem of Salez arXiv:1404.6647 / CPC 25 (2016) 436-447.
  Salez's own page (ar5iv 1404.6647) confirms: graphs have "loops and multiple
  edges allowed"; "the cnd matrices {Delta_ij} ... form a convex cone";
  sufficient condition "(iv) ... {e^{Delta_ij}} is cnd".

This script tests (D1) + (D4) exhaustively for f = E_0 on all connected
networkx atlas graphs with n <= 6, in two readings of the pair index set:
  faithful : i=j allowed (loop added at i); i != j adds a (possibly parallel) edge.
  diag0    : off-diagonal exactly as above, diagonal forced to 0.

Exact cnd test: B = (nI-J) Delta (nI-J) is negative semidefinite <=> Delta is cnd
(x^T B x = y^T Delta y with y = (nI-J)x ranging over the sum-zero hyperplane).
NSD is decided exactly via principal minors: (-1)^|S| det(B[S]) >= 0 for all S,
using Fraction arithmetic.  Numeric eigenvalues and integer witnesses for
violations are recorded as evidence.

ASCII only.  Run: python research/r1289b_salez_cnd.py
"""
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "research"))

from r1287_e0_admissibility import E0  # noqa: E402


def matmul(X, Y):
    n, k, m = len(X), len(Y), len(Y[0])
    return [[sum(X[i][t] * Y[t][j] for t in range(k)) for j in range(m)]
            for i in range(n)]


def centered_int(A, n):
    """B = (nI - J) A (nI - J); B is NSD iff A is cnd."""
    N = [[(n - 1) if i == j else -1 for j in range(n)] for i in range(n)]
    return matmul(matmul(N, A), N)


def det_exact(M):
    n = len(M)
    A = [[Fraction(x) for x in row] for row in M]
    det = Fraction(1)
    for c in range(n):
        piv = None
        for r in range(c, n):
            if A[r][c] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            det = -det
        det *= A[c][c]
        inv = Fraction(1) / A[c][c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                f = A[r][c] * inv
                for t in range(c, n):
                    A[r][t] -= f * A[c][t]
    return det


def nsd_principal_minors(B):
    """Exact NSD test.  NSD <=> (-1)^|S| det B[S] >= 0 for every nonempty S.
    Returns (ok, witness_subset, det_value)."""
    n = len(B)
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            d = det_exact([[B[i][j] for j in S] for i in S])
            if (k % 2 == 1 and d > 0) or (k % 2 == 0 and d < 0):
                return False, list(S), d
    return True, None, None


def quad_form(A, x):
    n = len(A)
    return sum(A[i][j] * x[i] * x[j] for i in range(n) for j in range(n))


def find_witness(A, n, bound):
    """Integer x with sum 0 and x^T A x > 0, entries in [-bound, bound]."""
    for x in itertools.product(range(-bound, bound + 1), repeat=n):
        if sum(x) == 0 and quad_form(A, x) > 0:
            return list(x)
    return None


def delta_matrix(n, edges, base):
    """Faithful Delta: add edge (i,j) (loop if i=j, parallel if present)."""
    D = [[0] * n for _ in range(n)]
    vals = []
    for i in range(n):
        for j in range(i, n):
            v = E0(n, edges + [(i, j)]) - base
            D[i][j] = D[j][i] = v
            vals.append(v)
    return D, vals


def main():
    # sanity checks against hand computations
    tri_pend = [(0, 1), (1, 2), (2, 0), (2, 3)]
    k4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    assert E0(3, [(0, 1), (1, 2), (2, 0)]) == 0
    assert E0(4, tri_pend) == 0
    assert E0(4, k4) == 1
    assert E0(6, [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]) == 1

    graphs = [g for g in nx.graph_atlas_g()
              if g.number_of_nodes() >= 1 and nx.is_connected(g)]

    rows = []
    fails_faithful = []
    fails_diag0 = []
    n_pairs_faithful = n_pairs_diag0 = 0
    hist = {0: 0, 1: 0}
    n_neg = n_big = 0
    n_all_zero = n_diag_zero = 0
    max_eig_faithful = max_eig_diag0 = -np.inf
    cnd_faithful_viol = cnd_diag0_viol = 0

    for G in graphs:
        n = G.number_of_nodes()
        edges = sorted(tuple(sorted(e)) for e in G.edges())
        base = E0(n, edges)
        D, vals = delta_matrix(n, edges, base)
        D0 = [[0 if i == j else D[i][j] for j in range(n)] for i in range(n)]
        n_pairs_faithful += len(vals)
        n_pairs_diag0 += n * (n - 1) // 2
        for v in vals:
            if v < 0:
                n_neg += 1
            if abs(v) > 1:
                n_big += 1
            hist[v] = hist.get(v, 0) + 1
        if all(v == 0 for v in vals):
            n_all_zero += 1
        if all(D[i][i] == 0 for i in range(n)):
            n_diag_zero += 1

        Bf = centered_int(D, n)
        B0 = centered_int(D0, n)
        okf, Sf, df = nsd_principal_minors(Bf)
        ok0, S0, d0 = nsd_principal_minors(B0)
        ef = float(np.linalg.eigvalsh(np.array(Bf, dtype=float)).max())
        e0 = float(np.linalg.eigvalsh(np.array(B0, dtype=float)).max())
        max_eig_faithful = max(max_eig_faithful, ef)
        max_eig_diag0 = max(max_eig_diag0, e0)

        if not okf:
            cnd_faithful_viol += 1
            w = find_witness(D, n, 1) or find_witness(D, n, 2)
            fails_faithful.append({
                "n": n, "edges": [list(e) for e in edges], "E0": base,
                "delta": D, "violating_subset": Sf, "det": str(df),
                "witness": w,
                "witness_qform": (quad_form(D, w) if w is not None else None)})
        if not ok0:
            cnd_diag0_viol += 1
            w0 = find_witness(D0, n, 1) or find_witness(D0, n, 2)
            fails_diag0.append({
                "n": n, "edges": [list(e) for e in edges], "E0": base,
                "delta_diag0": D0, "violating_subset": S0, "det": str(d0),
                "witness": w0,
                "witness_qform": (quad_form(D0, w0) if w0 is not None else None)})

        rows.append({"n": n, "edges": [list(e) for e in edges], "E0": base,
                     "delta": D, "cnd_faithful": okf, "cnd_diag0": ok0,
                     "max_eig_faithful": ef, "max_eig_diag0": e0})

    out = {
        "round": "R1289b",
        "date": "2026-10-07",
        "subject": "E_0 = n - f_pf (pseudoforest deletion number, vertex version)",
        "definitions_status": {
            "Delta_ij": "VERIFIED-SNIPPET Huang arXiv:1802.01619 Sec 2.2: "
                        "Delta^{G,f}_{ij} = f(G+ij) - f(G) for i,j in V(G)",
            "additive": "VERIFIED-SNIPPET: f(G)=f(G1)+f(G2) for disjoint unions",
            "lipschitz": "VERIFIED-SNIPPET: |Delta^{G,f}_{ij}| <= 1 for all G,i,j",
            "concave_cnd": "VERIFIED-SNIPPET: x.1=0 => x^T Delta^{G,f} x <= 0",
            "salez_own_concave_bullet": "NOT-FOUND (truncated in all retrieved "
                                        "snippets of arXiv:1404.6647)",
            "salez_props": "VERIFIED-SNIPPET ar5iv 1404.6647: cnd matrices form a "
                           "convex cone; sufficient condition: {e^{Delta_ij}} is cnd; "
                           "graphs have loops and multiple edges allowed"},
        "scope": {"graph_source": "networkx.graph_atlas_g(), connected, 1<=n<=6",
                  "n_graphs": len(graphs)},
        "variants": {
            "faithful": "Delta_ij = E0(G+ij)-E0(G); i=j adds a loop, i!=j adds a "
                        "(possibly parallel) edge",
            "diag0": "same for i!=j; diagonal forced to 0",
        },
        "counts": {
            "n_pairs_faithful": n_pairs_faithful,
            "n_pairs_diag0": n_pairs_diag0,
            "delta_value_histogram_faithful": hist,
            "monotonicity_violations": n_neg,
            "abs_delta_gt1_violations": n_big,
            "graphs_delta_all_zero": n_all_zero,
            "graphs_diag_all_zero": n_diag_zero,
            "cnd_faithful_violations": cnd_faithful_viol,
            "cnd_diag0_violations": cnd_diag0_viol,
            "max_numeric_eig_centered_faithful": max_eig_faithful,
            "max_numeric_eig_centered_diag0": max_eig_diag0,
        },
        "failures_faithful": fails_faithful,
        "failures_diag0": fails_diag0,
        "graph_rows": rows,
    }
    p = ROOT / "decycling_results" / "finiten" / "r1289b_salez_cnd.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=1), encoding="utf-8")

    print("graphs (connected atlas, n<=6):", len(graphs))
    print("pairs faithful / diag0:", n_pairs_faithful, "/", n_pairs_diag0)
    print("delta histogram (faithful):", hist)
    print("monotonicity violations (delta<0):", n_neg,
          "  |delta|>1 violations:", n_big)
    print("cnd violations faithful:", cnd_faithful_viol,
          "  diag0:", cnd_diag0_viol)
    print("max numeric eig of centered matrix: faithful %.3e  diag0 %.3e"
          % (max_eig_faithful, max_eig_diag0))
    print("->", p)


if __name__ == "__main__":
    main()
