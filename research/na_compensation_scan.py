"""R1191 -- randomised exact-shape scan for the compensation inequality.

Two quantities are probed on random small multigraphs with random POSITIVE
edge weights (log-uniform), for FOUR terminals (u,v,a,b) allowed to coincide:

  N(H)          = ZnotX*ZnotY - ZBad*Z           (must be >= 0)
  Phi(H-e,H/e)  = ZnotX(H-e)ZnotY(H/e) + ZnotX(H/e)ZnotY(H-e)
                  - ZBad(H-e)Z(H/e) - ZBad(H/e)Z(H-e)      (needed >= 0
                  for the deletion-contraction induction to close)

This is a counterexample hunter, not a proof: it reports the worst observed
values and any node where the sign is negative.
"""
import random
import sys

from fractions import Fraction

import numpy as np


def _find(par, x):
    r = x
    while par[r] != r:
        r = par[r]
    while par[x] != r:
        par[x], x = r, par[x]
    return r


def stats(n, edges, terms, w):
    """edges: [(i,j,k)] with k the weight index.  w: sequence of floats."""
    u, v, a, b = terms
    m = len(edges)
    Z = ZX = ZY = ZXY = ZD = ZnX = ZnY = ZB = 0.0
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
        if X:
            ZX += ww
        if Y:
            ZY += ww
        if X and Y:
            ZXY += ww
        if (not X) and (not Y) and cross:
            ZD += ww
        if not X:
            ZnX += ww
        if not Y:
            ZnY += ww
        if (not X) and (not Y) and (not cross):
            ZB += ww
    return dict(Z=Z, ZX=ZX, ZY=ZY, ZXY=ZXY, ZD=ZD, ZnX=ZnX, ZnY=ZnY, ZB=ZB)


def Nval(s):
    return s['ZnX'] * s['ZnY'] - s['ZB'] * s['Z']


def contract(n, edges, k, terms):
    i, j = edges[k][0], edges[k][1]
    mp, nxt = {}, 0
    for x in range(n):
        if x != j:
            mp[x] = nxt
            nxt += 1
    r = lambda x: mp[i] if x == j else mp[x]
    out = []
    for t, e in enumerate(edges):
        if t == k:
            continue
        x, y = r(e[0]), r(e[1])
        if x != y:
            out.append((x, y, e[2]))
    return nxt, out, tuple(r(x) for x in terms)


def rand_graph(rng, nmax=7, pmax=0.75, mmax=11):
    n = rng.randint(3, nmax)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    p = rng.uniform(0.25, pmax)
    E = [e for e in pairs if rng.random() < p]
    if rng.random() < 0.25 and E:                     # occasional multiedge
        E.append(rng.choice(E))
    if not E:
        E = [rng.choice(pairs)]
    E = E[:mmax]
    edges = [(i, j, k) for k, (i, j) in enumerate(E)]
    return n, edges


def main():
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 20260919)
    n_trial = int(sys.argv[2]) if len(sys.argv) > 2 else 4000
    worst_N = None
    worst_Phi = None
    neg_N = 0
    neg_Phi = 0
    tried_Phi = 0
    for it in range(n_trial):
        n, edges = rand_graph(rng)
        m = len(edges)
        terms = tuple(rng.randrange(n) for _ in range(4))
        for _ in range(3):
            w = [10 ** rng.uniform(-2, 1.5) for _ in range(m)]
            s = stats(n, edges, terms, w)
            nv = Nval(s)
            if worst_N is None or nv < worst_N[0]:
                worst_N = (nv, n, tuple(edges), terms, tuple(w))
            if nv < -1e-9:
                neg_N += 1
                print('NEG-N  n=%d E=%s terms=%s w=%s  N=%.3e'
                      % (n, [e[:2] for e in edges], terms, w, nv))
            # Phi on a random edge
            if m >= 2:
                k = rng.randrange(m)
                ed = [e for t, e in enumerate(edges) if t != k]
                nc, ec, tc = contract(n, edges, k, terms)
                try:
                    s0 = stats(n, ed, terms, w)
                    s1 = stats(nc, ec, tc, w)
                except IndexError:
                    continue
                ph = (s0['ZnX'] * s1['ZnY'] + s1['ZnX'] * s0['ZnY']
                      - s0['ZB'] * s1['Z'] - s1['ZB'] * s0['Z'])
                tried_Phi += 1
                if worst_Phi is None or ph < worst_Phi[0]:
                    worst_Phi = (ph, n, [e[:2] for e in edges], k,
                                 [e[:2] for e in ed], k in range(m), w)
                if ph < -1e-9:
                    neg_Phi += 1
                    print('NEG-PHI n=%d E=%s terms=%s e#%d w=%s Phi=%.3e'
                          % (n, [e[:2] for e in edges], terms, k, w, ph))
    print('trials=%d  neg_N=%d  neg_Phi=%d / %d' % (n_trial, neg_N, neg_Phi, tried_Phi))
    print('worst N = %.6e' % worst_N[0])
    print('worst Phi = %.6e' % worst_Phi[0])
    print('worst Phi witness: n=%d E=%s k=%d' % (worst_Phi[1], worst_Phi[2], worst_Phi[3]))


if __name__ == '__main__':
    main()
