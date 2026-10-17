# -*- coding: utf-8 -*-
"""
R1347-A -- shell coefficients of D_g(t) vs electrical network data.

For N (graph with g,a,b, extra neighbours y1,y2, ghost edges e1=ga, e2=gb):
  * D_g(t): uniform-weight value, shell coefficients c_k = [t^k] D_g(t);
  * c_{2n-4} = tau^2 * TI(e1,e2)^2  (verified C4=36);
  * electrical tables: tau, u_e(f) = b_e^T L^+ b_f for all edge pairs,
    potentials v_e = L^+ b_e.

Search for a closed form of c_{2n-5} in the electrical pool.

Usage: python research/r1347a_shells.py
"""
import sys
import numpy as np
import sympy as sp

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341k_general_decomp import D_g_sym


def shell_data(n, H_edges, extra, g, a, b):
    """returns c_k list (sympy-uniform), and electrical data on N."""
    t = sp.Symbol("t", positive=True)
    ds = {y: t for y in extra}
    Dg = sp.expand(D_g_sym(n, [(u, v, t) for (u, v) in H_edges], g, a, b, ds))
    poly = sp.Poly(Dg, t)
    deg = poly.degree()
    c = [poly.coeff_monomial(t ** k) for k in range(deg + 1)]
    # electrical on N
    Nedges = list(H_edges) + [(g, y) for y in extra]
    L = np.zeros((n, n))
    for (u, v) in Nedges:
        L[u, u] += 1
        L[v, v] += 1
        L[u, v] -= 1
        L[v, u] -= 1
    Lp = np.linalg.pinv(L)
    w, _ = np.linalg.eigh(L)
    nz = w[np.abs(w) > 1e-9]
    tau = np.prod(nz) / n
    bvecs = {}
    for i, (u, v) in enumerate(Nedges):
        bb = np.zeros(n)
        bb[u] = 1
        bb[v] = -1
        bvecs[i] = bb
    m = len(Nedges)
    U = np.zeros((m, m))
    for i in range(m):
        for j in range(m):
            U[i, j] = bvecs[i] @ Lp @ bvecs[j]
    return c, deg, tau, U, Nedges


def report(name, n, H_edges, extra, g, a, b):
    c, deg, tau, U, Nedges = shell_data(n, H_edges, extra, g, a, b)
    print(f"=== {name}: deg={deg}, shells c_k = {[int(x) for x in c]}")
    print(f"    tau={tau:.6f}")
    # e1,e2 indices: ghost edges are (g,a),(g,b) which are NOT in Nedges list
    # (N does not contain ghosts). TI operates on N with e1,e2 as the new edges:
    idx = {e: i for i, e in enumerate(Nedges)}
    m = len(Nedges)
    # b for ghost edges:
    def bvec(u, v):
        bb = np.zeros(n)
        bb[u] = 1
        bb[v] = -1
        return bb
    b1 = bvec(g, a)
    b2 = bvec(g, b)
    L = np.zeros((n, n))
    for (u, v) in Nedges:
        L[u, u] += 1
        L[v, v] += 1
        L[u, v] -= 1
        L[v, u] -= 1
    Lp = np.linalg.pinv(L)
    TI = b1 @ Lp @ b2
    print(f"    TI(e1,e2)={TI:.6f}, tau^2 TI^2={tau**2*TI**2:.6f}")
    if deg >= 4:
        print(f"    top shell c_{deg}={c[deg]} (claim tau^2TI^2)")
        print(f"    second shell c_{deg-1}={c[deg-1]}")
    return c, tau, U


def main():
    # C4 case
    report("C4", 5, [(1, 3), (3, 2), (2, 4), (4, 1)], [3, 4], 0, 1, 2)
    # K4e: H = K4 minus edge ab? use H=(1,3),(3,2),(2,4),(4,1),(1,2); extra 3,4
    report("K4e", 5, [(1, 3), (3, 2), (2, 4), (4, 1), (1, 2)], [3, 4], 0, 1, 2)
    # iso: H=(1,2); extra 3,4
    report("iso", 5, [(1, 2)], [3, 4], 0, 1, 2)
    # A: H=(1,3),(2,3),(3,4); extra 3,4 (parallel ghost transport)
    report("A", 5, [(1, 3), (2, 3), (3, 4)], [3, 4], 0, 1, 2)


if __name__ == "__main__":
    main()
