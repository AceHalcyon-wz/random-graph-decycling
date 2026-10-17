"""
R1276. Fast sparse-polynomial test of "X <= 0 for ALL weights" on 3-connected
graphs (candidate BASE CASES beyond K4).

"-X has all nonnegative coefficients" (as a polynomial in the edge weights) is an
ALL-WEIGHTS proof of X <= 0.  We compute X = Z^1 B^0 - Z^0 B^1 as a SPARSE integer
polynomial (dict exponent-tuple -> coeff) -- far faster than sympy -- for every
terminal pair and every edge of a graph.  ASCII only (D-79).
"""
import sys
import itertools
sys.path.insert(0, '.')


def poly_zb(n, edges, a, b, ie):
    others = [i for i in range(len(edges)) if i != ie]
    pos = {g: k for k, g in enumerate(others)}
    r = len(others)
    m = len(edges)
    Z = [{}, {}]
    B = [{}, {}]
    for mask in range(1 << m):
        par = list(range(n))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        s = 0
        exp = [0] * r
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
                    exp[pos[i]] += 1
        if not ok:
            continue
        t = tuple(exp)
        Z[s][t] = Z[s].get(t, 0) + 1
        if find(a) == find(b):
            B[s][t] = B[s].get(t, 0) + 1
    return Z, B


def pmul(P, Q):
    R = {}
    for e1, c1 in P.items():
        for e2, c2 in Q.items():
            e = tuple(x + y for x, y in zip(e1, e2))
            R[e] = R.get(e, 0) + c1 * c2
    return R


def psub(P, Q):
    R = dict(P)
    for e, c in Q.items():
        R[e] = R.get(e, 0) - c
    return {e: c for e, c in R.items() if c != 0}


def coeffwise_leq0(n, edges, a, b, ie):
    Z, B = poly_zb(n, edges, a, b, ie)
    X = psub(pmul(Z[1], B[0]), pmul(Z[0], B[1]))
    neg = {e: -c for e, c in X.items()}
    if not neg:
        return True, "zero"
    ok = all(c >= 0 for c in neg.values())
    return ok, ("coeffwise-nonneg" if ok else "MIXED(%d terms)" % len(neg))


def main():
    graphs = [
        ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        ("K5", 5, [(i, j) for i in range(5) for j in range(i + 1, 5)]),
        ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        ("prism3", 6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3),
                       (0, 3), (1, 4), (2, 5)]),
        ("W4", 5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]),
        ("K4+e", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)] + [(0, 1)]),
    ]
    for (name, n, E) in graphs:
        tot = ok = 0
        fails = []
        for (a, b) in itertools.combinations(range(n), 2):
            for ie in range(len(E)):
                tot += 1
                good, how = coeffwise_leq0(n, E, a, b, ie)
                if good:
                    ok += 1
                else:
                    fails.append((a, b, E[ie], how))
        print("  %-7s m=%2d  (terminal,edge) pairs %3d ; coeffwise X<=0 : %d"
              % (name, len(E), tot, ok), flush=True)
        for x in fails[:4]:
            print("       fail:", x, flush=True)


if __name__ == "__main__":
    main()
