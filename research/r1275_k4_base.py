"""
R1275. Is the K4-family a composable BASE CASE for X <= 0?

The class  C = < single edge >  under series/parallel is exactly two-terminal SP
(R1265).  To go BEYOND SP one needs extra base cases: 2-terminal networks whose
X <= 0 is provable, which can then be composed by series/parallel.  K4 is the
prototypical 3-connected (non-SP) obstruction, so we test, for K4 and K4-e and
K_{2,3}, EVERY terminal pair and EVERY edge, whether -X has all nonnegative
coefficients in the (symbolic) edge weights -- an ALL-WEIGHTS proof of X <= 0.
ASCII only (D-79).
"""
import sys
import itertools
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


def all_nonneg_x_leq0(edges, a, b, ie, n):
    syms = sp.symbols('w0:%d' % len(edges), positive=True)
    Z, B = zb_sym(n, edges, syms, a, b, ie)
    X = sp.expand(Z[1] * B[0] - Z[0] * B[1])
    negX = sp.expand(-X)
    if negX == 0:
        return True, "zero"
    P = sp.Poly(negX, *syms)
    ok = all(c >= 0 for c in P.coeffs())
    return ok, ("coeffwise-nonneg" if ok else "MIXED")


def cert_check():
    """The 6 K4 opposite-edge cases: X = -(be-cd)^2 - be(b+e+1) - cd(c+d+1) < 0,
    where b,c,d,e are the four cross-edge weights (terminal edge a and e's own
    weight f do not appear).  Verified symbolically (X-cert == 0) and numerically."""
    import random
    E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    syms = sp.symbols('a b c d e f', positive=True)
    a, b, c, d, e, f = syms
    Z, B = zb_sym(4, E, syms, 0, 1, E.index((2, 3)))
    X = sp.expand(Z[1] * B[0] - Z[0] * B[1])
    cert = -(b * e - c * d) ** 2 - b * e * (b + e + 1) - c * d * (c + d + 1)
    diff = sp.simplify(X - cert)
    rng = random.Random(1)
    good = 0
    for _ in range(200):
        sub = {v: sp.Rational(rng.randint(1, 9), rng.randint(1, 5)) for v in syms}
        xv = X.subs(sub)
        good += 1 if (xv == cert.subs(sub) and xv < 0) else 0
    print("  K4 opposite-edge certificate: X-cert = %s ; numeric %d/200"
          % (diff, good), flush=True)


def main():
    graphs = [
        ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        ("K4-e", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]),
        ("K23", 5, [(i, 2 + j) for i in range(2) for j in range(3)]),
        ("diamond", 4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]),
    ]
    for (name, n, E) in graphs:
        tot = ok = 0
        bad = []
        for (a, b) in itertools.combinations(range(n), 2):
            for ie in range(len(E)):
                tot += 1
                good, how = all_nonneg_x_leq0(E, a, b, ie, n)
                if good:
                    ok += 1
                else:
                    bad.append((a, b, E[ie]))
        print("  %-8s (terminal,edge) pairs %d ; X<=0 provable : %d"
              % (name, tot, ok), flush=True)
        for x in bad[:6]:
            print("       NOT provable coeffwise:", x, flush=True)
    cert_check()


if __name__ == "__main__":
    main()
