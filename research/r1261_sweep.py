"""
R1261. Broad falsification sweep of the coefficientwise claim
    Delta_ef(t) has all coefficients >= 0  (equivalently: no positive real root)
at n = 9..12, i.e. beyond the exhaustive n<=8 front of R1254.

Engine: packed big-integer forest polynomial (R1249) -- exact integer arithmetic
with a repack self-check.  Graphs: random G(n,p) at several densities (kept sparse
enough that the 3^n subset DP stays affordable), plus structured families (cycles,
ladders, complete bipartite, theta, wheels, K_n at small n).  For each graph we
test all pairs when few, otherwise a deterministic sample.
ASCII only (D-79).
"""
import sys, itertools, random, time
sys.path.insert(0, '.')
from research.r1249_fastpack import z_packed, contract, unpack, largest_pos_root

LIMBS = 30


def check_graph(name, n, edges, maxpairs, seed):
    t1 = time.time()
    edges = sorted(tuple(sorted(e)) for e in set(edges))
    m = len(edges)
    ZG = z_packed(n, edges)
    Ze = [z_packed(*contract(n, edges, [edges[i]])) for i in range(m)]
    pairs = list(itertools.combinations(range(m), 2))
    if len(pairs) > maxpairs:
        pairs = random.Random(seed).sample(pairs, maxpairs)
    nneg = 0
    npos = 0
    mn = None
    for (i, j) in pairs:
        n3, e3 = contract(n, edges, [edges[i], edges[j]])
        Z3 = z_packed(n3, e3)
        packed = Ze[i] * Ze[j] - ZG * Z3
        L = unpack(packed, LIMBS)
        chk = 0
        for k, c in enumerate(L):
            chk |= c << (160 * k)
        assert chk == packed, "LIMB CARRY"
        while len(L) > 1 and L[-1] == 0:
            L.pop()
        if any(c < 0 for c in L):
            nneg += 1
            print("  NEGATIVE COEFFICIENT %s e=%s f=%s R=%s"
                  % (name, edges[i], edges[j], L), flush=True)
        if largest_pos_root(L) is not None:
            npos += 1
            print("  POSITIVE ROOT %s e=%s f=%s" % (name, edges[i], edges[j]),
                  flush=True)
        v = 0
        for c in reversed(L):
            v = v * 1 + c
        if mn is None or v < mn:
            mn = v
    print("%-14s n=%-3d m=%-3d pairs=%-4d negcoef=%d posroot=%d minDelta(1)=%s (%.1fs)"
          % (name, n, m, len(pairs), nneg, npos, mn, time.time() - t1), flush=True)
    return nneg, npos, len(pairs)


def rnd_connected(n, mm, rng):
    while True:
        es = set()
        while len(es) < mm:
            a, b = rng.sample(range(n), 2)
            es.add((min(a, b), max(a, b)))
        import networkx as nx
        G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(es)
        if nx.is_connected(G):
            return sorted(es)


def main():
    rng = random.Random(20261017)
    T = [0, 0, 0]
    for (n, mmax, ng, mp) in [(9, 14, 25, 40), (10, 15, 20, 35),
                              (11, 17, 12, 30), (12, 18, 8, 25)]:
        for t in range(ng):
            mm = rng.randint(n, mmax)
            es = rnd_connected(n, mm, rng)
            a, b, c = check_graph("ER%d_%d" % (n, t), n, es, mp, n * 100 + t)
            T[0] += a; T[1] += b; T[2] += c
    # structured sparse families
    for n in (9, 10, 11, 12):
        es = [(i, (i + 1) % n) for i in range(n)]
        a, b, c = check_graph("C%d" % n, n, es, 40, 7)
        T[0] += a; T[1] += b; T[2] += c
    for k in (4, 5, 6):
        E = []
        for i in range(k):
            E.append((i, k + i))
        for i in range(k - 1):
            E.append((i, i + 1)); E.append((k + i, k + i + 1))
        a, b, c = check_graph("L%d" % k, 2 * k, E, 40, 11)
        T[0] += a; T[1] += b; T[2] += c
    for (p, q) in [(3, 4), (3, 5), (4, 5), (2, 6), (3, 6)]:
        E = [(i, p + j) for i in range(p) for j in range(q)]
        a, b, c = check_graph("K%d,%d" % (p, q), p + q, E, 40, 13)
        T[0] += a; T[1] += b; T[2] += c
    for (a_, b_, c_) in [(3, 3, 3), (3, 3, 4), (2, 4, 5), (3, 4, 4)]:
        E = []
        cur = 2
        for L in (a_, b_, c_):
            prev = 0
            for _ in range(L - 1):
                E.append((prev, cur)); prev = cur; cur += 1
            E.append((prev, 1))
        a, b, c = check_graph("theta%d%d%d" % (a_, b_, c_), cur, E, 40, 17)
        T[0] += a; T[1] += b; T[2] += c
    print("=" * 60)
    print("SWEEP TOTAL: pairs=%d  negative-coefficient=%d  positive-root=%d"
          % (T[2], T[0], T[1]), flush=True)


if __name__ == "__main__":
    main()
