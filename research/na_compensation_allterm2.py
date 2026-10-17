"""
R1206-C (fast): terminal-placement scan of the compensation inequality with a
hard workload budget.

Replaces the naive itertools.combinations sweep (which rebuilt a union-find per
subset and did not terminate on dense n=7 atlas graphs within 12 h).  Here the
forest enumeration is a DFS over edges with union-find rollback, so the work is
O(#forests * n) and is printed per graph.  Scope: atlas n in 4..7 with
m <= mmax, all 4-subsets of terminals, plus random sparse graphs n in 8..12.

Usage: python research/na_compensation_allterm2.py [mmax] [budget_seconds]
"""
import sys, itertools, time, random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import networkx as nx

CLASSES = ('XY', 'Xo', 'Yo', 'D', 'BAD')


def scan(n, edges, terms):
    """Return class -> counts by edge number, using DFS + union-find rollback."""
    u, v, a, b = terms
    m = len(edges)
    cnt = {c: [0] * n for c in CLASSES}
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    stack = []

    def rec(i, k):
        if i == m:
            ru, rv, ra, rb = find(u), find(v), find(a), find(b)
            X = ru == rv
            Y = ra == rb
            if X and Y:
                key = 'XY'
            elif X:
                key = 'Xo'
            elif Y:
                key = 'Yo'
            elif (ru == ra and rv == rb) or (ru == rb and rv == ra):
                key = 'D'
            else:
                key = 'BAD'
            cnt[key][k] += 1
            return
        rec(i + 1, k)                      # skip edge i
        if k + 1 <= n - 1:
            x, y = edges[i]
            rx, ry = find(x), find(y)
            if rx != ry:
                par[rx] = ry
                rec(i + 1, k + 1)
                par[rx] = rx                # rollback
    rec(0, 0)
    return cnt


def conv(p, q, deg):
    r = [0] * (deg + 1)
    for i, pi in enumerate(p):
        if pi:
            for j, qj in enumerate(q):
                if qj and i + j <= deg:
                    r[i + j] += pi * qj
    return r


def Nmin(n, cnt):
    deg = 2 * (n - 1)
    Z = [sum(cnt[c][i] for c in CLASSES) for i in range(n)]
    A = [cnt['Yo'][i] + cnt['D'][i] + cnt['BAD'][i] for i in range(n)]   # notX
    B = [cnt['Xo'][i] + cnt['D'][i] + cnt['BAD'][i] for i in range(n)]   # notY
    N = conv(A, B, deg)
    PZ = conv(cnt['BAD'][:], Z, deg)
    N = [N[i] - PZ[i] for i in range(deg + 1)]
    gates = (N[0] == 0 and N[1] == 0)
    return min(N), N, gates


def main():
    mmax = int(sys.argv[1]) if len(sys.argv) > 1 else 14
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 600.0
    t0 = time.time()
    tested = fails = 0
    gatebad = 0
    worst = []
    graphs = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if 4 <= n <= 7 and G.number_of_edges() <= mmax:
            graphs.append(G)
    rng = random.Random(11)
    for n in (8, 9, 10, 11, 12):
        for _ in range(6):
            G = nx.gnp_random_graph(n, 1.3 / n * 2, seed=rng.randrange(10 ** 6))
            if G.number_of_edges() <= mmax + 6:
                graphs.append(G)
    trimmed = False
    for G in graphs:
        if time.time() - t0 > budget:
            trimmed = True
            print('BUDGET reached; graphs processed: %d/%d' % (graphs.index(G), len(graphs)),
                  flush=True)
            break
        n = G.number_of_nodes()
        edges = list(G.edges())
        subs = list(itertools.combinations(range(n), 4))
        if len(subs) > 35:
            rng.shuffle(subs)
            subs = subs[:35]
        for terms in subs:
            cnt = scan(n, edges, terms)
            mn, N, gates = Nmin(n, cnt)
            tested += 1
            if not gates:
                gatebad += 1
                print('GATE[t^1]N != 0', sorted(edges), terms, flush=True)
            if mn < 0:
                fails += 1
                print('FAIL', sorted(edges), terms, mn, flush=True)
            if mn <= 0:
                worst.append((mn, n, len(edges), terms))
        print('done graph n=%d m=%d tested=%d elapsed=%.0fs'
              % (n, len(edges), tested, time.time() - t0), flush=True)
    print('TOTAL tested=%d fails=%d gatebad=%d trimmed=%s elapsed=%.0fs'
          % (tested, fails, gatebad, trimmed, time.time() - t0), flush=True)
    worst.sort()
    for w in worst[:6]:
        print('tight', w, flush=True)


if __name__ == '__main__':
    main()
