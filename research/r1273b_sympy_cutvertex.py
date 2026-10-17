"""
R1273b. Symbolic (all-weights) verification of the R1272 structural lemmas.

Weights are SYMBOLS, so a simplification to 0 (resp. to a polynomial with all
nonnegative coefficients) proves X = 0 (resp. X <= 0) for EVERY positive weight
assignment, not just sampled ones.  ASCII only (D-79).
"""
import sys
import sympy as sp
sys.path.insert(0, '.')


def zb_sym(n, edges, syms, a, b, ie):
    m = len(edges)
    Z = [sp.Integer(0), sp.Integer(0)]
    B = [sp.Integer(0), sp.Integer(0)]
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        w = sp.Integer(1)
        s = 0
        for i in range(m):
            if (mask >> i) & 1:
                u, v = edges[i]
                ru, rv = find(u), find(v)
                if ru == rv:
                    ok = False
                    break
                par[rv] = ru
                if i == ie:
                    s = 1
                else:
                    w = w * syms[i]
        if not ok:
            continue
        Z[s] += w
        if find(a) == find(b):
            B[s] += w
    return Z, B


def check(name, n, E, a, b, ie, expect_zero):
    syms = sp.symbols('w0:%d' % len(E), positive=True)
    Z, B = zb_sym(n, E, syms, a, b, ie)
    X = sp.expand(Z[1] * B[0] - Z[0] * B[1])
    if expect_zero:
        print("  %-14s  X == 0 ?  %s" % (name, sp.simplify(X) == 0), flush=True)
    else:
        negX = sp.expand(-X)
        P = sp.Poly(negX, *syms)
        coeffs = P.coeffs()
        allpos = all(c >= 0 for c in coeffs) and any(c > 0 for c in coeffs)
        print("  %-14s  -X has all coeffs >= 0 (and some > 0) : %s"
              % (name, allpos), flush=True)


def main():
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    # cut vertex: K4 block (v=3) + outside path 3-4-5 ; e inside K4
    E1 = K4 + [(3, 4), (4, 5)]
    check("cutvertex_K4", 6, E1, 4, 5, E1.index((0, 1)), True)
    K33 = [(i, 3 + j) for i in range(3) for j in range(3)]
    E2 = K33 + [(0, 6), (6, 7)]      # cut vertex 0 ; e inside K33
    check("cutvertex_K33", 8, E2, 6, 7, E2.index((1, 3)), True)
    E3 = [(0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (4, 5)]
    check("bridge_same", 6, E3, 0, 1, E3.index((2, 3)), True)
    check("bridge_sep", 6, E3, 0, 5, E3.index((2, 3)), False)


if __name__ == "__main__":
    main()
