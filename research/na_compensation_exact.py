"""R1191 -- EXACT (integer) decision of the compensation inequality.

In the correct gauge (uniform weight t, R1190), with

    cnt[cls][m] = number of spanning-edge-subsets that are forests with
                  exactly m edges and terminal class cls in {all,nX,nY,Bad},

we have
    N(t) = (sum_m nX_m t^m)(sum_m nY_m t^m) - (sum_m Bad_m t^m)(sum_m all_m t^m)
and
    N(t) >= 0 for all t > 0   <=>   every coefficient c_M is >= 0,
    c_M = sum_{i+j=M} ( nX_i nY_j - Bad_i all_j ).

All arithmetic below is Python integers -- no floating point anywhere, so the
verdicts are exact.  Reported per structural class:
    disconnected / leafy (min degree 1) / 2edge (>=2 but a cut vertex) /
    2conn / 3conn
"""
import random
import sys

import networkx as nx

from na_compensation_uniform import layer_counts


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


def Ncoeffs(c):
    m = len(c['all']) - 1
    out = []
    for M in range(2 * m + 1):
        s = 0
        for i in range(m + 1):
            j = M - i
            if 0 <= j <= m:
                s += c['nX'][i] * c['nY'][j] - c['Bad'][i] * c['all'][j]
        out.append(s)
    return out


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 11
    ntr = int(sys.argv[2]) if len(sys.argv) > 2 else 4000
    rng = random.Random(seed)
    stat = {}
    worst = {}
    for _ in range(ntr):
        n = rng.randint(4, 9)
        p = rng.uniform(0.3, 0.85)
        G = nx.gnp_random_graph(n, p, seed=rng.randrange(10 ** 9))
        if rng.random() < 0.2:                    # add a multi-edge
            E = sorted(G.edges())
            if E:
                e = rng.choice(E)
                G.add_edge(*e)
        E = sorted(G.edges())
        if not E or len(E) > 12:
            continue
        cls = graph_class(G)
        eg = [(i, j, k) for k, (i, j) in enumerate(E)]
        for distinct in (True, False):
            terms = (tuple(rng.sample(range(n), 4)) if distinct
                     else tuple(rng.randrange(n) for _ in range(4)))
            cs = Ncoeffs(layer_counts(n, eg, terms))
            key = (cls, 'distinct' if distinct else 'coincide')
            st = stat.setdefault(key, [0, 0, 0])       # triple-negative, neg-coeff, total
            st[2] += 1
            mn = min(cs)
            if mn < 0:
                st[0] += 1
                if any(c < 0 for c in cs):
                    st[1] += 1
                cur = worst.get(key)
                if cur is None or mn < cur[0]:
                    worst[key] = (mn, n, E, terms, cs)
    print('%-13s %-9s %10s %12s %8s' % ('class', 'terms', 'neg coeff', 'total', 'rate'))
    for key in sorted(stat):
        a, b, t = stat[key]
        print('%-13s %-9s %10d %12d %7.2f%%' % (key[0], key[1], a, t,
                                                100.0 * a / max(t, 1)))
    print()
    for key in sorted(worst):
        mn, n, E, terms, cs = worst[key]
        print('min coefficient %d  (%s/%s)  n=%d m=%d terms=%s\n   E=%s\n   coeffs=%s'
              % (mn, key[0], key[1], n, len(E), terms, E, cs))


if __name__ == '__main__':
    main()
