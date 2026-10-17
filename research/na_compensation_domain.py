"""R1191 -- localise the exact domain of the compensation inequality.

Previous run (independent random weights, arbitrary graphs) produced N < 0.
Both restrictions matter and are tested separately here:

  * graph class: connected / min-degree >= 2 / 2-connected / 3-connected
  * weights:     uniform (all edges = t)  vs  independent random
  * terminals:   four distinct  vs  arbitrary (coincidences allowed)

Output: for every combination, the count of N < 0 over many trials, plus the
smallest (fewest-edge) witness found.
"""
import random
import sys

import networkx as nx


def _find(par, x):
    r = x
    while par[r] != r:
        r = par[r]
    while par[x] != r:
        par[x], x = r, par[x]
    return r


def Nval(n, edges, terms, w):
    u, v, a, b = terms
    m = len(edges)
    Z = ZnX = ZnY = ZB = 0.0
    for mask in range(1 << m):
        par = list(range(n))
        ok = True
        ww = 1.0
        for k in range(m):
            if (mask >> k) & 1:
                i, j, ki = edges[k]
                ri, rj = _find(par, i), _find(par, j)
                if ri == rj:
                    ok = False
                    break
                par[ri] = rj
                ww *= w[ki]
        if not ok:
            continue
        X = _find(par, u) == _find(par, v)
        Y = _find(par, a) == _find(par, b)
        cross = ((_find(par, u) == _find(par, a) and _find(par, v) == _find(par, b)) or
                 (_find(par, u) == _find(par, b) and _find(par, v) == _find(par, a)))
        Z += ww
        if not X:
            ZnX += ww
        if not Y:
            ZnY += ww
        if (not X) and (not Y) and (not cross):
            ZB += ww
    return ZnX * ZnY - ZB * Z


def graph_class(G):
    if not nx.is_connected(G):
        return 'disconnected'
    if min(d for _, d in G.degree()) < 2:
        return 'leafy'
    if nx.is_biconnected(G):
        if nx.node_connectivity(G) >= 3:
            return '3conn'
        return '2conn'
    return '2edge'


def rand_simple(rng, n, p):
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p:
                G.add_edge(i, j)
    return G


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
    rng = random.Random(seed)
    cnt = {}
    worst = {}
    for it in range(ntr):
        n = rng.randint(4, 9)
        p = rng.uniform(0.35, 0.85)
        G = rand_simple(rng, n, p)
        E = sorted(G.edges())
        if not E or len(E) > 13:
            continue
        cls = graph_class(G)
        edges = [(i, j, k) for k, (i, j) in enumerate(E)]
        m = len(edges)
        for distinct in (True, False):
            for _ in range(2):
                if distinct:
                    terms = tuple(rng.sample(range(n), 4))
                else:
                    terms = tuple(rng.randrange(n) for _ in range(4))
                for uniform in (True, False):
                    if uniform:
                        w = [10 ** rng.uniform(-1.5, 1.0)] * m
                    else:
                        w = [10 ** rng.uniform(-1.5, 1.0) for _ in range(m)]
                    nv = Nval(n, edges, terms, w)
                    key = (cls, 'distinct' if distinct else 'coincide',
                           'unif' if uniform else 'indep')
                    cnt[key] = cnt.get(key, [0, 0])
                    cnt[key][1] += 1
                    if nv < -1e-9:
                        cnt[key][0] += 1
                        cur = worst.get(key)
                        if cur is None or m < cur[0]:
                            worst[key] = (m, n, E, terms, w, nv)
    print('%-14s %-10s %-6s  %8s %8s' % ('class', 'terms', 'w', 'neg', 'total'))
    for key in sorted(cnt):
        print('%-14s %-10s %-6s  %8d %8d' % (key[0], key[1], key[2],
                                             cnt[key][0], cnt[key][1]))
    print()
    for key in sorted(worst):
        m, n, E, terms, w, nv = worst[key]
        print('smallest witness %-14s %-10s %-6s : m=%d n=%d E=%s terms=%s N=%.3e'
              % (key[0], key[1], key[2], m, n, E, terms, nv))


if __name__ == '__main__':
    main()
