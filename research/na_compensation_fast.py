"""R1191 -- fast EXACT decider for the uniform-gauge compensation inequality.

Key trick: for a graph H with m edges, enumerate every edge subset ONCE, and
record   hist[(m_F, conn_mask)] = number of forests with that edge count and
that VERTEX-PAIR connectivity pattern (bitmask over all n(n-1)/2 vertex pairs).
Every terminal quadruple (u,v,a,b) is then a pure table lookup:

    X = bit(u,v),  Y = bit(a,b),
    cross = (bit(u,a)&bit(v,b)) | (bit(u,b)&bit(v,a)),
    Bad = not X and not Y and not cross,

and the layer counts follow.  The verdict is the exact integer polynomial

    N(t) = (sum_i nX_i t^i)(sum_j nY_j t^j) - (sum_i Bad_i t^i)(sum_j all_j t^j)

-- all coefficients >= 0 is a PROOF of N(t) >= 0 for every t > 0, at that H.
"""
import itertools
import sys

import networkx as nx


def _find(par, x):
    r = x
    while par[r] != r:
        r = par[r]
    while par[x] != r:
        par[x], x = r, par[x]
    return r


def hist_of(n, E):
    m = len(E)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    pidx = {p: k for k, p in enumerate(pairs)}
    hist = {}
    for mask in range(1 << m):
        par = list(range(n))
        ok, sz = True, 0
        for k in range(m):
            if (mask >> k) & 1:
                i, j = E[k]
                ri, rj = _find(par, i), _find(par, j)
                if ri == rj:
                    ok = False
                    break
                par[ri] = rj
                sz += 1
        if not ok:
            continue
        cm = 0
        for k, (i, j) in enumerate(pairs):
            if _find(par, i) == _find(par, j):
                cm |= 1 << k
        hist[(sz, cm)] = hist.get((sz, cm), 0) + 1
    return hist, pidx, m


def decide(n, E, hist, pidx, m, terms):
    u, v, a, b = terms

    def pbit(x, y):
        return None if x == y else (1 << pidx[(min(x, y), max(x, y))])

    bx, by = pbit(u, v), pbit(a, b)
    cuv = (pbit(u, a), pbit(v, b))
    cub = (pbit(u, b), pbit(v, a))

    def hit(cm, p):
        return True if p is None else bool(cm & p)

    nX = [0] * (m + 1)
    nY = [0] * (m + 1)
    Bad = [0] * (m + 1)
    allc = [0] * (m + 1)
    for (sz, cm), c in hist.items():
        allc[sz] += c
        X = hit(cm, bx)
        Y = hit(cm, by)
        cross = (hit(cm, cuv[0]) and hit(cm, cuv[1])) or \
                (hit(cm, cub[0]) and hit(cm, cub[1]))
        if not X:
            nX[sz] += c
        if not Y:
            nY[sz] += c
        if (not X) and (not Y) and (not cross):
            Bad[sz] += c
    coeffs = []
    for M in range(2 * m + 1):
        s = 0
        for i in range(m + 1):
            j = M - i
            if 0 <= j <= m:
                s += nX[i] * nY[j] - Bad[i] * allc[j]
        coeffs.append(s)
    return min(coeffs), coeffs


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'atlas'
    per_graph = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    worst = None
    cnt = {}
    neg = 0
    tot = 0
    import random
    rng = random.Random(20260919)
    graphs = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if 4 <= n <= 7:
            E = sorted(G.edges())
            if len(E) <= 12:
                graphs.append((n, E))
    print('graphs under test:', len(graphs))
    for (n, E) in graphs:
        hist, pidx, m = hist_of(n, E)
        terms_all = list(itertools.product(range(n), repeat=4))
        if len(terms_all) > per_graph:
            rng.shuffle(terms_all)
            terms_all = terms_all[:per_graph]
        for terms in terms_all:
            tot += 1
            mn, coeffs = decide(n, E, hist, pidx, m, terms)
            cls = ('conn' if (m == 0 or nx.is_connected(nx.Graph(E)))
                   else 'disconn')
            st = cnt.setdefault(cls, [0, 0])
            st[1] += 1
            if mn < 0:
                st[0] += 1
                neg += 1
                print('NEG  n=%d E=%s terms=%s  coeffs=%s' % (n, E, terms, coeffs))
            if worst is None or mn < worst[0]:
                worst = (mn, n, E, terms)
    print('configs=%d  negative=%d' % (tot, neg))
    for k in sorted(cnt):
        print('  %-8s %d / %d' % (k, cnt[k][0], cnt[k][1]))
    print('worst min-coefficient %d at n=%d E=%s terms=%s' % worst)


if __name__ == '__main__':
    main()
