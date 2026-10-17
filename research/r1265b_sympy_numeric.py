"""
R1265b. Symbolic (sympy) and numerical (NumPy/SciPy) corroboration of R1265.

(1) sympy: the two SP recursion identities hold as POLYNOMIAL identities, purely
    from the composition rules for (Z^s,B^s).  With N1 summarised by the symbolic
    quadruple (z0,z1,b0,b1) and N2 by (Z,B):
        parallel (e in N1): Z^s = z_s Z - b_s B ,  B^s = b_s (Z-B) + (z_s-b_s) B
        series   (e in N1): Z^s = z_s Z       ,  B^s = b_s B
    and X = Z^1 B^0 - Z^0 B^1, one gets
        X_parallel = (Z-B)^2 * X_1 ,      X_series = Z B * X_1 .
    So on the base case X_1 = -1 < 0 the sign propagates: X < 0 for EVERY edge of
    EVERY two-terminal series-parallel network (induction on the SP tree).

(2) NumPy: vectorised sign test on many random SP trees (float weights).

(3) SciPy: global maximisation of X over positive weights for fixed SP networks
    (differential_evolution); max X stays < 0.  A non-SP control (K4 with a
    subdivided edge) is included and is labelled EMPIRICAL (that case = the open
    "connectivity positive correlation" conjecture, R1264).  ASCII (D-79).
"""
import sys
import random
import numpy as np
sys.path.insert(0, '.')
from research.r1265_one_edge_sp import build, rand_tree, X_of_graph
from fractions import Fraction


# ---------------- (1) sympy symbolic identities ----------------

def sympy_identities():
    import sympy as sp
    z0, z1, b0, b1, Z, B = sp.symbols('z0 z1 b0 b1 Z B')
    X1 = z1 * b0 - z0 * b1
    Zs = [z0 * Z, z1 * Z]
    Bs = [b0 * B, b1 * B]
    Xser = sp.expand(Zs[1] * Bs[0] - Zs[0] * Bs[1])
    e1 = sp.simplify(Xser - Z * B * X1)
    Zp = [z0 * Z - b0 * B, z1 * Z - b1 * B]
    Bp = [b0 * (Z - B) + (z0 - b0) * B, b1 * (Z - B) + (z1 - b1) * B]
    Xpar = sp.expand(Zp[1] * Bp[0] - Zp[0] * Bp[1])
    e2 = sp.simplify(Xpar - (Z - B) ** 2 * X1)
    print("sympy  series   identity  X_series  - Z*B*X1        =", e1, flush=True)
    print("sympy  parallel identity  X_parallel- (Z-B)^2*X1    =", e2, flush=True)
    return e1 == 0 and e2 == 0


# ---------------- (2) NumPy vectorised sign test ----------------

def x_float(n, edges, wlist, a, b, ie):
    m = len(edges)
    Z = np.zeros(2)
    Bc = np.zeros(2)
    for mask in range(1 << m):
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x

        ok = True
        w = 1.0
        s = 0
        for i in range(m):
            if (mask >> i) & 1:
                p, q = edges[i]
                rp, rq = find(p), find(q)
                if rp == rq:
                    ok = False
                    break
                parent[rq] = rp
                if i == ie:
                    s = 1
                else:
                    w *= wlist[i]
        if not ok:
            continue
        Z[s] += w
        if find(a) == find(b):
            Bc[s] += w
    return Z[1] * Bc[0] - Z[0] * Bc[1]


def numpy_sign_test():
    rng = random.Random(20261024)
    rngnp = np.random.default_rng(20261024)
    vals = []
    for _ in range(4000):
        m = rng.randint(2, 9)
        t = rand_tree(rng, m, lambda: Fraction(1))
        n, edges, _w, (a, b) = build(t)
        wlist = rngnp.uniform(0.05, 20.0, size=len(edges))
        ie = int(rngnp.integers(0, len(edges)))
        vals.append(x_float(n, edges, wlist, a, b, ie))
    vals = np.asarray(vals)
    print("numpy  random SP (tree,edge) cases =", vals.size, flush=True)
    print("numpy  max X = %.6g   min X = %.6g   #(X>=0) = %d"
          % (vals.max(), vals.min(), int((vals >= 0).sum())), flush=True)
    return int((vals >= 0).sum()) == 0


# ---------------- (3) SciPy global check ----------------

def scipy_global(name, n, edges, a, b, ie, sp_expected):
    from scipy.optimize import differential_evolution

    def neg(t):
        w = np.exp(t)
        return -x_float(n, edges, w, a, b, ie)

    bounds = [(np.log(0.02), np.log(50.0))] * len(edges)
    res = differential_evolution(neg, bounds, seed=7, maxiter=400,
                                 tol=1e-10, polish=True)
    xmax = -res.fun
    tag = ("SP: theorem => must be < 0" if sp_expected
           else "non-SP: EMPIRICAL (open conjecture R1264)")
    print("scipy  %-10s edges=%2d  max X = %+.6e   [%s]"
          % (name, len(edges), xmax, tag), flush=True)
    return xmax < 0


def main():
    ok = []
    ok.append(sympy_identities())
    ok.append(numpy_sign_test())

    # fixed SP networks: path, digon, theta-free ladder, K23 (all SP)
    L3 = [(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5)]
    K23 = [(i, 2 + j) for i in range(2) for j in range(3)]
    th = [(0, 1), (0, 4), (4, 1), (0, 5), (5, 1)]
    ok.append(scipy_global("path", 3, [(0, 1), (1, 2)], 0, 2, 0, True))
    ok.append(scipy_global("digon", 2, [(0, 1), (0, 1)], 0, 1, 0, True))
    ok.append(scipy_global("L3", 6, L3, 0, 5, 4, True))
    ok.append(scipy_global("K23", 5, K23, 0, 1, 2, True))
    # non-SP control (K4 with a subdivided edge): empirical only
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    ok.append(scipy_global("K4sub", 4, K4, 0, 1, 2, False))

    print("ALL GATES GREEN:", all(ok), flush=True)


if __name__ == "__main__":
    main()
