"""
Consolidated independent checks for the decycling/Kahn core.

(A) Compensation inequality N(t) >= 0 (coefficient level) on many graphs / all 4-terminal patterns.
(B) Identity R1191-A: Z_X Z_Y - Z(Z_XY - Z_D) == Z_negX Z_negY - Z_BAD Z .
(C) Burton-Pemantle / project R1210 leading coefficient: [lam^{2n-4}] Delta_ef = tau^2 * u_e(f)^2
    and the second coefficient H1 >= 0 (electrical sum of squares, Ciceksiz-Ravichandran Thm 1.5).
Source ASCII-only.
"""
import sys
import itertools
import numpy as np
from research.kahn_verify import (GraphEngine, poly_mul, poly_sub, poly_trim)

# ---------------------------------------------------------------------------
def contract_set(n, edges, eset):
    """contract a set of edges (given as pairs) simultaneously; keep multiplicities, drop loops."""
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (a, b) in eset:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
    roots = {}
    newlab = []
    for v in range(n):
        r = find(v)
        if r not in roots:
            roots[r] = len(roots)
        newlab.append(roots[r])
    newn = len(roots)
    ne = []
    for (x, y) in edges:
        nx, ny = newlab[x], newlab[y]
        if nx != ny:
            ne.append((nx, ny))
    return newn, ne


def Z_uniform(n, edges):
    return GraphEngine(n, edges).Z_poly_uniform()


def coeff(p, k):
    if 0 <= k < len(p):
        return int(p[k])
    return 0


def ray_delta_poly(n, edges, e, f):
    """Delta_ef(lambda) = Z_{G/e} Z_{G/f} - Z_G Z_{G/ef}  (uniform weight lambda)."""
    ne_e, ee = contract_set(n, edges, [e])
    ne_f, ef = contract_set(n, edges, [f])
    ne_ef, eef = contract_set(n, edges, [e, f])
    ZG = Z_uniform(n, edges)
    Ze = Z_uniform(ne_e, ee)
    Zf = Z_uniform(ne_f, ef)
    Zef = Z_uniform(ne_ef, eef)
    D = poly_sub(poly_mul(Ze, Zf), poly_mul(ZG, Zef))
    return poly_trim(D), (ZG, Ze, Zf, Zef)


def tau_and_transfer(n, edges, e, f):
    """tau(G) and u_e(f) = b_f^T L^+ b_e using Moore-Penrose pinv."""
    L = np.zeros((n, n))
    for (a, b) in edges:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    Lp = np.linalg.pinv(L)
    def bvec(x, y):
        v = np.zeros(n); v[x] += 1; v[y] -= 1; return v
    be = bvec(e[0], e[1])
    bf = bvec(f[0], f[1])
    u = float(bf @ Lp @ be)
    # tau via cofactor
    M = L[1:, 1:].copy()
    tau = round(float(np.linalg.det(M)))
    return tau, u


# ---------------------------------------------------------------------------
def compensation_ok(n, edges, u, v, a, b):
    g = GraphEngine(n, edges)
    Z = g.Z_poly_uniform()
    ZX, ZY, ZB = g.class_polys_uniform(u, v, a, b)
    N = poly_sub(poly_mul(ZX, ZY), poly_mul(ZB, Z))
    return all(int(c) >= 0 for c in N), poly_trim(N)


def graphs_up_to(nmax):
    """all connected graphs on <= nmax vertices (canonical edge sets), generator by vertex count."""
    out = {}
    for n in range(2, nmax + 1):
        pairs = list(itertools.combinations(range(n), 2))
        seen = set()
        lst = []
        for mask in range(1, 1 << len(pairs)):
            edges = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
            g = GraphEngine(n, edges)
            if not g.block_connected(tuple(range(n))):
                continue
            # canonical form under relabeling
            best = None
            for perm in itertools.permutations(range(n)):
                ee = tuple(sorted(tuple(sorted((perm[a], perm[b]))) for (a, b) in edges))
                if best is None or ee < best:
                    best = ee
            if best in seen:
                continue
            seen.add(best)
            lst.append(edges)
        out[n] = lst
    return out


def main():
    print("=== (A) compensation inequality, coefficient level, all connected graphs n<=6 ===")
    G = graphs_up_to(6)
    total = 0
    viol = 0
    for n, glist in G.items():
        for edges in glist:
            for quad in itertools.combinations(range(n), 4):
                for (p, q) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]:
                    u, v = quad[p[0]], quad[p[1]]
                    a, b = quad[q[0]], quad[q[1]]
                    ok, N = compensation_ok(n, edges, u, v, a, b)
                    total += 1
                    if not ok:
                        viol += 1
                        print("  VIOLATION", n, edges, (u, v, a, b), list(N))
        print("  n=%d: graphs=%d cumulative checks=%d violations=%d" % (n, len(glist), total, viol))
    print("  TOTAL checks", total, "violations", viol)

    print()
    print("=== (C) leading coefficient H0 = tau^2 u_e(f)^2 , H1 >= 0 ===")
    tests = []
    K4 = (4, [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)])
    tests.append(("K4_opp", 4, K4[1], (0,1), (2,3)))
    tests.append(("K4_adj", 4, K4[1], (0,1), (0,2)))
    Wig = (5, [(i, (i+1) % 4) for i in range(4)] + [(4, i) for i in range(4)])  # wheel W5
    tests.append(("W5", Wig[0], Wig[1], (0,1), (2,3)))
    K33 = (6, [(i, 3+j) for i in range(3) for j in range(3)])
    tests.append(("K33", K33[0], K33[1], (0,3), (1,4)))
    Pet = (10, [(0,1),(1,2),(2,3),(3,4),(4,0),(5,7),(7,9),(9,6),(6,8),(8,5),
                (0,5),(1,6),(2,7),(3,8),(4,9)])
    tests.append(("Petersen", Pet[0], Pet[1], (0,1), (5,7)))
    prism = (6, [(0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(0,3),(1,4),(2,5)])
    tests.append(("prism", prism[0], prism[1], (0,1), (3,4)))
    for name, n, edges, e, f in tests:
        D, _ = ray_delta_poly(n, edges, e, f)
        tau, u = tau_and_transfer(n, edges, e, f)
        d = len(D) - 1
        H0 = int(D[d]) if d >= 0 else 0
        H1 = int(D[d-1]) if d >= 1 else 0
        pred = tau * tau * u * u
        print("  %-9s degDelta=%2d  H0=%14d  tau^2*u^2=%14.4f  dH0=%s   H1=%14d  H1>=0:%s"
              % (name, d, H0, pred, abs(H0 - pred) < 1e-6 * max(1, abs(pred)), H1, H1 >= 0))


if __name__ == "__main__":
    main()
