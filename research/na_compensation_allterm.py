"""
R1206: exhaustive terminal-placement test of the compensation inequality.

Claim under test (uniform edge weight t^{|F|}):
    N(t) := Z_{notX} Z_{notY} - Z_BAD Z >= 0  for all t > 0,
equivalently all coefficients of N are non-negative.

All previous scans sampled the terminal 4-set.  Here we scan ALL 4-subsets of
terminals over the full atlas (n <= 7), so that a failure caused by an exotic
terminal placement cannot hide.

Usage:  python research/na_compensation_allterm.py [mode]
        mode = small | mid | all   (default: small)
"""
import sys, json, itertools, random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import networkx as nx

CLASSES = ('XY', 'Xo', 'Yo', 'D', 'BAD')


def class_counts(n, edges, terms):
    """Return dict class -> list of counts by number of edges (0..n-1)."""
    u, v, a, b = terms
    m = len(edges)
    cnt = {k: [0] * n for k in CLASSES}
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x

    for k in range(0, n):
        for comb in itertools.combinations(range(m), k):
            for i in range(n):
                par[i] = i
            ok = True
            for ei in comb:
                x, y = edges[ei]
                rx, ry = find(x), find(y)
                if rx == ry:
                    ok = False
                    break
                par[rx] = ry
            if not ok:
                continue
            ru, rv, ra, rb = find(u), find(v), find(a), find(b)
            X = (ru == rv)
            Y = (ra == rb)
            if X and Y:
                key = 'XY'
            elif X:
                key = 'Xo'
            elif Y:
                key = 'Yo'
            else:
                key = 'D' if ((ru == ra and rv == rb) or (ru == rb and rv == ra)) else 'BAD'
            cnt[key][k] += 1
    return cnt


def conv(p, q, deg):
    r = [0] * (deg + 1)
    for i, pi in enumerate(p):
        if pi:
            for j, qj in enumerate(q):
                if qj and i + j <= deg:
                    r[i + j] += pi * qj
    return r


def check_counts(n, cnt):
    """Return (minNcoef, Npoly, Zpoly, class_sums)."""
    deg = 2 * (n - 1)
    Z = [0] * n
    for k in CLASSES:
        for i in range(n):
            Z[i] += cnt[k][i]
    # notX = Yo + D + BAD ; notY = Xo + D + BAD  (Xo has X, so it is NOT in notX)
    A = [cnt['Yo'][i] + cnt['D'][i] + cnt['BAD'][i] for i in range(n)]
    B = [cnt['Xo'][i] + cnt['D'][i] + cnt['BAD'][i] for i in range(n)]
    P = cnt['BAD'][:]
    N = conv(A, B, deg)
    PZ = conv(P, Z, deg)
    N = [N[i] - (PZ[i] if i < len(PZ) else 0) for i in range(deg + 1)]
    return min(N), N, Z


def polyval(coef, t):
    s = 0.0
    for c in reversed(coef):
        s = s * t + c
    return s


def scan_graphs(mode):
    graphs = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < 4:
            continue
        if n <= 6:
            graphs.append(G)
        elif n == 7 and mode in ('mid', 'all'):
            graphs.append(G)
    random.seed(20260919)
    rng = random.Random(20260919)
    # random sparse graphs, n = 8..14
    extra = []
    if mode in ('mid', 'all'):
        for n in (8, 9, 10, 11, 12, 14):
            for _ in range(12):
                p = rng.choice([1.2, 1.4, 1.8]) / n * 2
                G = nx.gnp_random_graph(n, min(0.9, p), seed=rng.randrange(10 ** 6))
                extra.append(G)
    return graphs, extra


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'small'
    graphs, extra = scan_graphs(mode)
    allG = list(graphs) + extra
    worst = []
    nfail = 0
    ntest = 0
    for G in allG:
        n = G.number_of_nodes()
        edges = list(G.edges())
        m = len(edges)
        if mode == 'small' and n == 7:
            continue
        if mode != 'all' and n == 7 and m > 12:
            # sample terminals only
            subs = rng_subsets(n, 6)
        else:
            subs = list(itertools.combinations(range(n), 4))
        for terms in subs:
            cnt = class_counts(n, edges, terms)
            mn, N, Z = check_counts(n, cnt)
            ntest += 1
            if mn < 0:
                nfail += 1
                print('FAIL', sorted(G.edges()), terms, mn, flush=True)
            # tightness diagnostics: ratio Cov / mu[D] at t = 12.18
            t = 12.183
            Zv = polyval(Z, t)
            if Zv > 0:
                AX = sum(c * t ** i for i, c in enumerate(
                    [cnt['Xo'][i] + cnt['Yo'][i] + cnt['D'][i] + cnt['BAD'][i] for i in range(n)]))
                BX = AX
                PY = sum(c * t ** i for i, c in enumerate([cnt['BAD'][i] for i in range(n)]))
                Dv = sum(c * t ** i for i, c in enumerate([cnt['D'][i] for i in range(n)]))
                XYv = sum(c * t ** i for i, c in enumerate([cnt['XY'][i] for i in range(n)]))
                muD = Dv / Zv
                if muD > 0:
                    cov = XYv / Zv - ((AX - PY) / Zv) * 0  # placeholder
                    worst.append((mn, float(muD), n, m, terms))
    worst.sort(key=lambda r: r[0])
    print('tested', ntest, 'configs; failures', nfail, flush=True)
    for w in worst[:10]:
        print('tightconfig mincoef=%d muD=%.6g n=%d m=%d terms=%s' % w, flush=True)


def rng_subsets(n, k):
    r = random.Random(7)
    out = set()
    while len(out) < k:
        s = tuple(sorted(r.sample(range(n), 4)))
        out.add(s)
    return sorted(out)


if __name__ == '__main__':
    main()
