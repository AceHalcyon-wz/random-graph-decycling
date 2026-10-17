"""R1192 -- fast exact decider for the structural decomposition

    N = ( W_{D_1} - W_{D_2} )^2 + R ,      R >= 0  (conjecturally coeffwise)

with D_1 = (notX)(notY)(u~a)(v~b), D_2 = (notX)(notY)(u~b)(v~a).  Same integer
layer-convolution machinery as na_compensation_fast.py.
"""
import itertools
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


def forests_of(n, E):
    m = len(E)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    pidx = {p: k for k, p in enumerate(pairs)}
    out = []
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
        out.append((sz, cm))
    return out, pidx, m


def conv(P, Q):
    r = [0] * (len(P) + len(Q) - 1)
    for i, x in enumerate(P):
        if x:
            for j, y in enumerate(Q):
                if y:
                    r[i + j] += x * y
    return r


def decide(n, forests, pidx, m, terms):
    u, v, a, b = terms

    def pbit(x, y):
        return None if x == y else (1 << pidx[(min(x, y), max(x, y))])

    def hit(cm, p):
        return True if p is None else bool(cm & p)

    bx, by = pbit(u, v), pbit(a, b)
    c1 = (pbit(u, a), pbit(v, b))
    c2 = (pbit(u, b), pbit(v, a))
    A = [0] * (m + 1)
    nX = [0] * (m + 1)
    nY = [0] * (m + 1)
    B = [0] * (m + 1)
    D1 = [0] * (m + 1)
    D2 = [0] * (m + 1)
    for (sz, cm) in forests:
        A[sz] += 1
        X = hit(cm, bx)
        Y = hit(cm, by)
        if not X:
            nX[sz] += 1
        if not Y:
            nY[sz] += 1
        if (not X) and (not Y):
            if hit(cm, c1[0]) and hit(cm, c1[1]):
                D1[sz] += 1
            elif hit(cm, c2[0]) and hit(cm, c2[1]):
                D2[sz] += 1
            else:
                B[sz] += 1
    cNY = conv(nX, nY)
    cBA = conv(B, A)
    Nc = [0] * (2 * m + 1)
    for i in range(len(Nc)):
        Nc[i] = (cNY[i] if i < len(cNY) else 0) - (cBA[i] if i < len(cBA) else 0)
    d11, d12, d22 = conv(D1, D1), conv(D1, D2), conv(D2, D2)
    Sc = [0] * (2 * m + 1)
    for i in range(len(Sc)):
        Sc[i] = ((d11[i] if i < len(d11) else 0)
                 - 2 * (d12[i] if i < len(d12) else 0)
                 + (d22[i] if i < len(d22) else 0))
    Rc = [Nc[i] - Sc[i] for i in range(len(Nc))]
    return min(Nc), min(Rc), Nc, Rc


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'atlas'
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    rng = random.Random(31337)
    negN = negR = tot = 0
    worst = None
    graphs = []
    if mode == 'atlas':
        for G in nx.graph_atlas_g():
            n = G.number_of_nodes()
            if 4 <= n <= 7:
                E = sorted(G.edges())
                if 1 <= len(E) <= 11:
                    graphs.append((n, E))
        print('atlas graphs:', len(graphs))
    else:
        for _ in range(400):
            n = rng.randint(8, 13)
            G = nx.gnp_random_graph(n, rng.uniform(0.25, 0.8),
                                    seed=rng.randrange(10 ** 9))
            E = sorted(G.edges())
            if 8 <= len(E) <= 13:
                graphs.append((n, E))
        print('random graphs:', len(graphs))
    for (n, E) in graphs:
        forests, pidx, m = forests_of(n, E)
        terms_all = list(itertools.product(range(n), repeat=4))
        if len(terms_all) > per:
            rng.shuffle(terms_all)
            terms_all = terms_all[:per]
        for terms in terms_all:
            tot += 1
            mnN, mnR, Nc, Rc = decide(n, forests, pidx, m, terms)
            if mnN < 0:
                negN += 1
                print('NEG-N n=%d E=%s terms=%s coeffs=%s' % (n, E, terms, Nc))
            if mnR < 0:
                negR += 1
                if worst is None or mnR < worst[0]:
                    worst = (mnR, n, E, terms, Rc)
    print('configs=%d   N-negative=%d   R-negative=%d' % (tot, negN, negR))
    if worst:
        print('worst R min coeff %d  n=%d terms=%s' % (worst[0], worst[1], worst[3]))
        print('  E=%s' % (worst[2],))
        print('  R coeffs=%s' % (worst[4],))


if __name__ == '__main__':
    main()
