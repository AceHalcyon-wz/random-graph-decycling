"""
R1271. Fast search: is there a SIMPLE two-terminal network (N,a,b) and an edge e
such that min_{g != e} C_{N,g,e} > 0 ?  (R1270's counterexample was a MULTIGRAPH;
if simple graphs always admit a "good" g, the del-contr induction might still be
salvageable, so this decides it.)

C is computed from ONE cached forest list per graph via deletion/contraction
filters, with integer weights (exact).  ASCII only (D-79).
"""
import sys
import random
sys.path.insert(0, '.')


def precompute(n, edges, W):
    m = len(edges)
    forests = []
    for mask in range(1 << m):
        par = list(range(n))
        ok = True
        P = 1
        for i in range(m):
            if (mask >> i) & 1:
                u, v = edges[i]
                ru = u
                while par[ru] != ru:
                    ru = par[ru]
                rv = v
                while par[rv] != rv:
                    rv = par[rv]
                if ru == rv:
                    ok = False
                    break
                par[rv] = ru
                P *= W[i]
        if ok:
            forests.append((mask, tuple(par), P))
    return forests


def root(par, x):
    while par[x] != x:
        x = par[x]
    return x


def stats(forests, W, a, b, ie, excl_ig, gbit):
    """(z0,z1,b0,b1); exclude weight of ie (and of ig if excl_ig>=0);
    keep only forests with g-bit = gbit (None = all)."""
    z0 = z1 = b0 = b1 = 0
    Wi = W[ie]
    Wg = W[excl_ig] if excl_ig >= 0 else 1
    for (mask, par, P) in forests:
        if gbit is not None and ((mask >> excl_ig) & 1) != gbit:
            continue
        w = P
        if (mask >> ie) & 1:
            w //= Wi
        if excl_ig >= 0 and ((mask >> excl_ig) & 1):
            w //= Wg
        s = (mask >> ie) & 1
        if s:
            z1 += w
        else:
            z0 += w
        if root(par, a) == root(par, b):
            if s:
                b1 += w
            else:
                b0 += w
    return z0, z1, b0, b1


def Xval(forests, W, a, b, ie):
    z0, z1, b0, b1 = stats(forests, W, a, b, ie, -1, None)
    return z1 * b0 - z0 * b1


def Cval(forests, W, a, b, ie, ig):
    """Return the NUMERATOR of C (integer): C = (XN - Xd - wg^2 Xc)/wg, wg>0, so
    sign(C) = sign(numerator)."""
    z0, z1, b0, b1 = stats(forests, W, a, b, ie, -1, None)
    XN = z1 * b0 - z0 * b1
    z0, z1, b0, b1 = stats(forests, W, a, b, ie, ig, 0)
    Xd = z1 * b0 - z0 * b1
    z0, z1, b0, b1 = stats(forests, W, a, b, ie, ig, 1)
    Xc = z1 * b0 - z0 * b1
    wg = W[ig]
    return XN - Xd - wg * wg * Xc


def main():
    rng = random.Random(20261103)
    found = 0
    tested = 0
    ex = []
    trials = 0
    while tested < 3000 and trials < 200000:
        trials += 1
        n = rng.randint(7, 11)
        es = set()
        p = rng.uniform(0.45, 0.9)
        for u in range(n):
            for v in range(u + 1, n):
                if rng.random() < p:
                    es.add((u, v))
        E = sorted(es)
        m = len(E)
        if m < 8 or m > 11:
            continue
        W = [rng.randint(1, 5) for _ in range(m)]
        forests = precompute(n, E, W)
        a, b = rng.sample(range(n), 2)
        for ie in range(m):
            tested += 1
            best = None
            for ig in range(m):
                if ig == ie:
                    continue
                C = Cval(forests, W, a, b, ie, ig)
                if C is None:
                    best = None
                    break
                if best is None or C < best:
                    best = C
            if best is not None and best > 0:
                found += 1
                if len(ex) < 10:
                    ex.append((n, E, a, b, E[ie], best))
    print("simple two-terminal (N,a,b,e) tests: %d" % tested, flush=True)
    print("  with min_g C > 0 : %d" % found, flush=True)
    for e in ex:
        print("   ", e, flush=True)


if __name__ == "__main__":
    main()
