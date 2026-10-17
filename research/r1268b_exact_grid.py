"""
R1268b. EXACT (big-integer) grid search for X > 0 on non-SP two-terminal networks.

Motivation: the float search (r1268) is UNRELIABLE -- X = A^1 B^0 - A^0 B^1 is a
tiny relative difference of huge products, so float64 gives spurious X>0 (up to
1e14) by catastrophic cancellation.  Here A^s,B^s are evaluated with PYTHON BIG
INTEGERS at integer weights, so X is exact.  We report max X per (graph,a,b,e).

X <= 0 is expected (R1263/R1265); a true X > 0 would falsify the 2-cut reduction
of Kahn's separated configuration.  ASCII only (D-79).
"""
import sys
import itertools
sys.path.insert(0, '.')


def int_polys(n, edges, a, b, ie):
    others = [i for i in range(len(edges)) if i != ie]
    pos = {g: k for k, g in enumerate(others)}
    r = len(others)
    acc = {}
    m = len(edges)
    for mask in range(1 << m):
        parent = list(range(n))

        def find(x):
            while parent[x] != x:
                x = parent[x]
            return x

        ok = True
        s = 0
        exp = [0] * r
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
                    exp[pos[i]] += 1
        if not ok:
            continue
        c = 1 if find(a) == find(b) else 0
        t = tuple(exp)
        d = acc.setdefault((s, c), {})
        d[t] = d.get(t, 0) + 1
    return acc, r


def evalp(poly, W):
    tot = 0
    for exp, co in poly.items():
        p = co
        for k, e in enumerate(exp):
            if e:
                p *= W[k] ** e
        tot += p
    return tot


def maxX(n, edges, a, b, ie, vals):
    acc, r = int_polys(n, edges, a, b, ie)
    if r > 10:
        return None, None
    A0 = acc.get((0, 0), {})
    A1 = acc.get((1, 0), {})
    B0 = acc.get((0, 1), {})
    B1 = acc.get((1, 1), {})
    best = None
    arg = None
    for W in itertools.product(vals, repeat=r):
        X = (evalp(A1, W) * evalp(B0, W) - evalp(A0, W) * evalp(B1, W))
        if best is None or X > best:
            best = X
            arg = W
    return best, arg


def main():
    graphs = [
        ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (1, 2, 3, 4)),
        ("K4sub", 5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (3, 4)], (1, 2, 3, 4)),
        ("diamond+", 5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (2, 3), (3, 4)], (1, 2, 3)),
        ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)], (1, 2)),
        ("K5", 5, [(i, j) for i in range(5) for j in range(i + 1, 5)], (1, 2)),
        ("petersen", 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (1, 6), (2, 7), (3, 8), (4, 9), (5, 7), (7, 9), (9, 6), (6, 8), (8, 5)], ()),
    ]
    overall = None
    overall_arg = None
    for (name, n, edges, vals) in graphs:
        if not vals:
            print("  %-9s skipped (too many edges for grid)" % name, flush=True)
            continue
        m = len(edges)
        gmax = None
        garg = None
        for a in range(n):
            for b in range(a + 1, n):
                for ie in range(m):
                    X, W = maxX(n, edges, a, b, ie, vals)
                    if X is None:
                        continue
                    if gmax is None or X > gmax:
                        gmax = X
                        garg = (a, b, edges[ie], W)
        print("  %-9s edges=%2d  grid=%s  max X = %s   %s"
              % (name, m, "1.." + str(vals[-1]), gmax,
                 "(>0 !!)" if (gmax is not None and gmax > 0) else ""), flush=True)
        if gmax is not None and (overall is None or gmax > overall):
            overall = gmax
            overall_arg = (name, garg)
    print("OVERALL exact max X = %s  at %s" % (overall, overall_arg), flush=True)
    print("FALSIFIED (true X>0 found):", (overall is not None and overall > 0),
          flush=True)


if __name__ == "__main__":
    main()
