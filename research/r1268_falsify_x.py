"""
R1268. Adversarial FALSIFICATION search for the one-edge inequality X <= 0.

*** WARNING (added after R1268b): THIS FLOAT VERSION IS UNRELIABLE. ***
X = A^1 B^0 - A^0 B^1 is a tiny relative difference of huge products, so float64
suffers catastrophic cancellation and differential_evolution reports spurious
X > 0 (up to 1e14).  Use research/r1268b_exact_grid.py (exact big-integer) for
any sign decision.  Kept only to document the trap (see D-121).

X(N,e) is a polynomial in the edge weights (excluding e).  We precompute the four
polynomials Z^0,Z^1,B^0,B^1 (lists of monomials) once per (graph, terminals, e),
then maximise X = Z^1 B^0 - Z^0 B^1 over POSITIVE weights with SciPy
differential_evolution.  If any (graph, terminals, e) admits X > 0, the
R1262/R1263/R1265 reduction of Kahn's separated configuration is FALSIFIED.
Graphs include non-SP ones (K4, K5, K33, subdivided K4, random dense).  ASCII (D-79).
"""
import sys
import random
import numpy as np
sys.path.insert(0, '.')
from scipy.optimize import differential_evolution


def build_polys(n, edges, a, b, ie):
    """Return four (exps ndarray, coeffs ndarray) for Z^0,Z^1,B^0,B^1.
    exps columns index the edges OTHER than ie."""
    others = [i for i in range(len(edges)) if i != ie]
    pos = {g: k for k, g in enumerate(others)}
    r = len(others)
    acc = {(s, c): {} for s in (0, 1) for c in (0, 1)}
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
        key = (s, c)
        t = tuple(exp)
        acc[key][t] = acc[key].get(t, 0) + 1
    out = {}
    for key in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        items = list(acc[key].items())
        if items:
            E = np.array([it[0] for it in items], dtype=float)
            Cf = np.array([it[1] for it in items], dtype=float)
        else:
            E = np.zeros((1, r))
            Cf = np.zeros(1)
        out[key] = (E, Cf)
    return out


def make_Xeval(polys):
    Z0, Z1 = polys[(0, 0)], polys[(1, 0)]
    B0, B1 = polys[(0, 1)], polys[(1, 1)]

    def val(u):
        w = np.exp(u)
        def P(EC):
            E, Cf = EC
            return float((Cf * np.exp(E @ np.log(w))).sum())
        return P(Z1) * P(B0) - P(Z0) * P(B1)
    return val


def search(name, n, edges, samples, seedbase=100):
    rng = random.Random(seedbase)
    best = -np.inf
    bestinfo = None
    combos = []
    for _ in range(samples):
        a, b = rng.sample(range(n), 2)
        ie = rng.randrange(len(edges))
        combos.append((a, b, ie))
    for (a, b, ie) in combos:
        polys = build_polys(n, edges, a, b, ie)
        xe = make_Xeval(polys)
        r = len(edges) - 1
        bounds = [(-8.0, 8.0)] * r
        res = differential_evolution(lambda u: -xe(u), bounds, seed=100 + ie,
                                     maxiter=200, tol=1e-11, polish=True,
                                     popsize=12)
        v = -res.fun
        if v > best:
            best = v
            bestinfo = (a, b, edges[ie])
    print("  %-10s edges=%2d  max X = %+.6e   at a=%d b=%d e=%s"
          % (name, len(edges), best, bestinfo[0], bestinfo[1], bestinfo[2]),
          flush=True)
    return best


def main():
    graphs = []
    graphs.append(("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]))
    graphs.append(("K4sub", 5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (3, 4)]))
    graphs.append(("K5", 5, [(i, j) for i in range(5) for j in range(i + 1, 5)]))
    graphs.append(("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]))
    graphs.append(("diamond+", 5, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (2, 3), (3, 4)]))
    rng = random.Random(7)
    for t in range(3):
        n = rng.randint(6, 7)
        es = set()
        while len(es) < 11:
            u, v = rng.sample(range(n), 2)
            es.add((u, v))
        graphs.append(("rand n=%d #%d" % (n, t), n, sorted(es)))

    worst = -np.inf
    for (name, n, edges) in graphs:
        if len(edges) - 1 > 13:
            continue
        v = search(name, n, edges, samples=6, seedbase=1000 + n)
        worst = max(worst, v)
    print("OVERALL max X over all tested (graph,terminals,e) = %+.6e" % worst,
          flush=True)
    print("FALSIFIED (found X>0):", worst > 0, flush=True)


if __name__ == "__main__":
    main()
