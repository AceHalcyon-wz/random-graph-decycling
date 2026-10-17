"""
R1262b. The ONE-EDGE lemma behind the cross factorization (R1262).

X(N,e) = A^1 B^0 - A^0 B^1, where A^s / B^s sum forests of the two-terminal
network N with (e in F)=s and a NOT~ b / a ~ b respectively (weights excluding e).
Equivalently X(N,e) = Z^0(N) Z^1(N) ( p1 - p0 ) with p_s = P(a NOT~ b | e-inc = s),
so "X >= 0" is the single-edge conditional statement
    "conditioning on e in F does not decrease the probability that a,b are
     disconnected"  (= a monotonicity form of negative correlation).

R1262 (exact, 9/9) showed  Delta_G(e,f) = X(N1,e) X(N2,f)  whenever a 2-cut
separates e and f, and R1261b showed this is the case for EVERY stuck pair.  So
the SP case reduces to:  "SP two-terminal network  =>  X(N,e) coefficientwise >= 0
for every edge e".  This script tests that, on random S/P networks and on a
non-SP control set.  ASCII only (D-79).
"""
import sys, random, itertools
sys.path.insert(0, '.')
import research.r1250_multivar_delta as M
from research.r1257c_parallel_coeff import poly_add
from research.r1251_sp_conjecture import gen_sp


def one_class_poly(n, edges, ie, a, b):
    """dict (cls, conn) -> poly over the edges other than ie; cls = e in F ? 1 : 0."""
    others = [i for i in range(len(edges)) if i != ie]
    pos = {g: k for k, g in enumerate(others)}
    parent = list(range(n))
    res = {(c, s): {} for c in (0, 1) for s in (0, 1)}
    m = len(edges)

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def rec(i, exp, cls):
        if i == m:
            s = 1 if find(a) == find(b) else 0
            d = res[(cls, s)]
            d[exp] = d.get(exp, 0) + 1
            return
        rec(i + 1, exp, cls)
        p, q = edges[i]
        rp, rq = find(p), find(q)
        if rp != rq:
            parent[rq] = rp
            if i == ie:
                rec(i + 1, exp, 1)
            else:
                k = pos[i]
                ne = list(exp)
                ne[k] += 1
                rec(i + 1, tuple(ne), cls)
            parent[rq] = rq

    rec(0, tuple([0] * len(others)), 0)
    return res


def X_poly(n, edges, ie, a, b):
    r = one_class_poly(n, edges, ie, a, b)
    nv = len(edges) - 1
    A1, A0 = r[(1, 0)], r[(0, 0)]
    B1, B0 = r[(1, 1)], r[(0, 1)]
    return M.poly_sub(M.poly_mul(A1, B0, nv), M.poly_mul(A0, B1, nv))


def minc(p):
    return min(p.values()) if p else None


def main():
    rng = random.Random(20261019)
    tot = neg = 0
    ex = []
    trials = 0
    while tot < 300 and trials < 4000:
        trials += 1
        n, edges = gen_sp(rng.randrange(3, 9), rng)
        if len(edges) > 10:
            continue
        for ie in range(len(edges)):
            X = X_poly(n, edges, ie, 0, 1)
            tot += 1
            mc = minc(X)
            if mc is not None and mc < 0:
                neg += 1
                if len(ex) < 8:
                    ex.append((n, edges, edges[ie], mc))
    print("SP two-terminal networks (random S/P, m<=10): (network,edge) cases = %d"
          % tot, flush=True)
    print("  X(N,e) has a NEGATIVE coefficient : %d" % neg, flush=True)
    for e in ex:
        print("   X<0 example:", e, flush=True)

    # non-SP control: subdivide edges of K4 / K33 / K5
    ctrl_neg = ctrl_tot = 0
    bases = {
        "K4": [(i, j) for i in range(4) for j in range(i + 1, 4)],
        "K33": [(i, 3 + j) for i in range(3) for j in range(3)],
    }
    for name, E0 in bases.items():
        for t in range(25):
            es = list(E0)
            n = max(max(e) for e in es) + 1
            i = rng.randrange(len(es))
            a, b = es[i]
            es[i] = (a, n); es.append((n, b)); n += 1
            if len(es) > 11:
                continue
            for ie in range(len(es)):
                X = X_poly(n, es, ie, es[0][0] if False else 0, 1)
                ctrl_tot += 1
                mc = minc(X)
                if mc is not None and mc < 0:
                    ctrl_neg += 1
    print("non-SP control (subdivided K4/K33): cases=%d, X<0 count=%d"
          % (ctrl_tot, ctrl_neg), flush=True)


if __name__ == "__main__":
    main()
