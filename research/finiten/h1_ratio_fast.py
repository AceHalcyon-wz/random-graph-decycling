"""R1960: margin of H1-DOM  H0[Q(G-e)+Q(G-f)] >= B|dQ|  on large graphs.

All quantities via electrical data:
  tau(G) = Kirchhoff determinant;  Q = tau_2/tau via RSW resistance formula;
  H0 = tau(G)^2 u_e(f)^2 with u_e(f) = b_f^T L^+ b_e.
"""
import numpy as np, itertools, random, sys

def lap(n, edges):
    L = np.zeros((n, n))
    for a, b in edges:
        L[a, a] += 1; L[b, b] += 1; L[a, b] -= 1; L[b, a] -= 1
    return L

def tau_of(n, edges):
    L = lap(n, edges)
    return round(np.linalg.det(L[1:, 1:]))

def pinv(n, edges):
    return np.linalg.pinv(lap(n, edges))

def resist(n, edges, Li, a, b):
    e = np.zeros(n); e[a] += 1; e[b] -= 1
    return float(e @ Li @ e)

def Q_rsw(n, edges, Li=None):
    if Li is None:
        Li = pinv(n, edges)
    val = 0.0
    for (a, b) in edges:
        val += 0.25 * resist(n, edges, Li, a, b) ** 2
    o = 0
    for (a, b) in edges:
        val += 0.75 * (resist(n, edges, Li, a, o) - resist(n, edges, Li, b, o)) ** 2
    return val

def ratio(n, edges, u, v, w):
    def eidx(a, b):
        for i, (x, y) in enumerate(edges):
            if {x, y} == {a, b}:
                return i
        return None
    ie, jf = eidx(u, v), eidx(v, w)
    if ie is None or jf is None:
        return None
    ed = [e for i, e in enumerate(edges) if i != ie]
    ef = [e for i, e in enumerate(edges) if i != jf]
    efd = [e for i, e in enumerate(ed) if i != (jf - (1 if jf > ie else 0))]
    Li = pinv(n, edges)
    be = np.zeros(n); be[u] += 1; be[v] -= 1
    bf = np.zeros(n); bf[v] += 1; bf[w] -= 1
    uef = float(bf @ Li @ be)
    tG = tau_of(n, edges); tDe = tau_of(n, ed); tDf = tau_of(n, ef); tDef = tau_of(n, efd)
    if min(tG, tDe, tDf, tDef) <= 0:
        return None
    QG = Q_rsw(n, edges, Li); QDe = Q_rsw(n, ed); QDf = Q_rsw(n, ef); QDef = Q_rsw(n, efd)
    A = tDe * tDf; B = tG * tDef; H0 = A - B
    dQ = QDe + QDf - QG - QDef
    H1 = A * (QDe + QDf) - B * (QG + QDef)
    if B * abs(dQ) == 0:
        return None
    return H0 * (QDe + QDf) / (B * abs(dQ)), uef, H1 / B

def main():
    res = []
    for n in range(4, 13):
        edges = list(itertools.combinations(range(n), 2))
        for v in range(n):
            nb = [x for x in range(n) if x != v]
            for u, w in itertools.combinations(nb, 2):
                r = ratio(n, edges, u, v, w)
                if r:
                    res.append((r[0], 'K%d' % n, r[1], r[2]))
    for (a, b) in [(2, 3), (3, 3), (4, 4), (3, 5), (2, 10), (5, 5)]:
        n = a + b
        edges = [(i, a + j) for i in range(a) for j in range(b)]
        for v in range(n):
            nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
            for u, w in itertools.combinations(nb, 2):
                r = ratio(n, edges, u, v, w)
                if r:
                    res.append((r[0], 'K%d,%d' % (a, b), r[1], r[2]))
    for n in range(4, 21):
        edges = [(i, (i + 1) % n) for i in range(n)]
        for v in range(n):
            r = ratio(n, edges, (v - 1) % n, v, (v + 1) % n)
            if r:
                res.append((r[0], 'C%d' % n, r[1], r[2]))
    # wheels
    for n in range(6, 16):
        edges = [(0, i) for i in range(1, n)] + [(i, i + 1) for i in range(1, n - 1)] + [(n - 1, 1)]
        for v in range(n):
            nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
            for u, w in itertools.combinations(nb, 2):
                r = ratio(n, edges, u, v, w)
                if r:
                    res.append((r[0], 'W%d' % (n - 1), r[1], r[2]))
    rng = random.Random(4242)
    for _ in range(40):
        n = rng.randint(8, 22)
        allp = list(itertools.combinations(range(n), 2))
        m = rng.randint(int(0.5 * len(allp)), int(0.95 * len(allp)))
        edges = rng.sample(allp, m)
        for _ in range(3):
            v = rng.randrange(n)
            nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
            if len(nb) < 2:
                continue
            u, w = rng.sample(nb, 2)
            r = ratio(n, edges, u, v, w)
            if r:
                res.append((r[0], 'r%d/%d' % (n, m), r[1], r[2]))
    res.sort()
    print('cases', len(res))
    for x in res[:12]:
        print('min %.5f  %s  u_e(f)=%.4g  H1/B=%.4g' % (x[0], x[1], x[2], x[3]))
    print('---')
    for x in res[-4:]:
        print('max %.5f  %s' % (x[0], x[1]))
    print('H1<0:', sum(1 for x in res if x[3] < -1e-9), ' min H1/B: %.4g' % min(x[3] for x in res))

if __name__ == '__main__':
    main()
