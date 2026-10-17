"""R1192 -- the reachable cone of the five-class weight vector.

Q's symmetric matrix has signature (2,2,1) (user's sympy run: eigenvalues
1/2, -1/2, (1+-sqrt5)/2, 0), so Q is NOT a Lorentzian (1,4) form: positivity
of N cannot come from the quadratic form alone.  It must come from relations
between the five class sums that hold because they come from the SAME graph.

This script maps out the reachable cone
    W = (W_XY, W_Xo, W_Yo, W_D, W_BAD)(H, u,v,a,b, t)
over atlas graphs n <= 7 (all terminals sampled) plus kernels, at several t,
in the normalised coordinates mu_class = W_class / Z, and tests candidate
structural constraints that could make Q >= 0 provable.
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


def layer5(n, edges, terms, m):
    """edges: [(i,j,k)] ints.  Returns dict of five integer layer-count vectors."""
    u, v, a, b = terms
    cnt = {k: [0] * (m + 1) for k in ('all', 'XY', 'Xo', 'Yo', 'D', 'B')}
    for mask in range(1 << m):
        par = list(range(n))
        ok, sz = True, 0
        for k in range(m):
            if (mask >> k) & 1:
                i, j, _ = edges[k]
                ri, rj = _find(par, i), _find(par, j)
                if ri == rj:
                    ok = False
                    break
                par[ri] = rj
                sz += 1
        if not ok:
            continue
        X = _find(par, u) == _find(par, v)
        Y = _find(par, a) == _find(par, b)
        cross = ((_find(par, u) == _find(par, a) and _find(par, v) == _find(par, b)) or
                 (_find(par, u) == _find(par, b) and _find(par, v) == _find(par, a)))
        cnt['all'][sz] += 1
        if X and Y:
            cnt['XY'][sz] += 1
        elif X:
            cnt['Xo'][sz] += 1
        elif Y:
            cnt['Yo'][sz] += 1
        elif cross:
            cnt['D'][sz] += 1
        else:
            cnt['B'][sz] += 1
    return cnt


def ev(arr, t):
    s = 0.0
    p = 1.0
    for a in arr:
        s += a * p
        p *= t
    return s


def main():
    rng = random.Random(20260919)
    ts = [0.25, 0.5, 1.0, 2.0, 5.0]
    graphs = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if 4 <= n <= 7:
            E = sorted(G.edges())
            if 1 <= len(E) <= 11:
                graphs.append((n, E))
    rows = []
    for (n, E) in graphs:
        eg = [(i, j, k) for k, (i, j) in enumerate(E)]
        m = len(E)
        terms_all = list(itertools.product(range(n), repeat=4))
        rng.shuffle(terms_all)
        for terms in terms_all[:6]:
            c = layer5(n, eg, terms, m)
            for t in ts:
                Z = ev(c['all'], t)
                XY, Xo, Yo, D, B = (ev(c[kk], t) for kk in ('XY', 'Xo', 'Yo', 'D', 'B'))
                rows.append((t, n, tuple(E), terms, Z, XY, Xo, Yo, D, B))
    print('configs:', len(rows))
    # verdicts on candidate structural constraints (count violations)
    cands = {
        'Q>=0 (target)': lambda Z, XY, Xo, Yo, D, B: Xo * Yo + D * (Xo + Yo + D + B) - XY * B,
        'XY<=Xo+Yo+D': lambda Z, XY, Xo, Yo, D, B: Xo + Yo + D - XY,
        'B<=Xo+Yo+D': lambda Z, XY, Xo, Yo, D, B: Xo + Yo + D - B,
        'XY<=B+D': lambda Z, XY, Xo, Yo, D, B: B + D - XY,
        'B<=D+Yo': lambda Z, XY, Xo, Yo, D, B: D + Yo - B,
        'XY*B<=Xo*Yo': lambda Z, XY, Xo, Yo, D, B: Xo * Yo - XY * B,
        'XY*B<=D*Z': lambda Z, XY, Xo, Yo, D, B: D * Z - XY * B,
        'hatZ<=cXY': lambda Z, XY, Xo, Yo, D, B: XY - 0.0,
    }
    for name, f in cands.items():
        if name == 'hatZ<=cXY':
            continue
        bad = 0
        worst = None
        for row in rows:
            t, n, E, terms, Z, XY, Xo, Yo, D, B = row
            val = f(Z, XY, Xo, Yo, D, B)
            if val < -1e-9:
                bad += 1
                if worst is None or val < worst[0]:
                    worst = (val, n, E, terms, t, Z, XY, Xo, Yo, D, B)
        print('%-16s violations=%-7d / %d' % (name, bad, len(rows)))
        if bad and worst and name == 'XY*B<=Xo*Yo':
            print('    worst', ['%.4g' % x if isinstance(x, float) else x for x in worst])
    # ranges of normalised coordinates
    print()
    keys = ('XY', 'Xo', 'Yo', 'D', 'B')
    ext = {k: [9, -9] for k in keys}
    for row in rows:
        t, n, E, terms, Z, XY, Xo, Yo, D, B = row
        for k, val in zip(keys, (XY, Xo, Yo, D, B)):
            r = val / Z
            ext[k][0] = min(ext[k][0], r)
            ext[k][1] = max(ext[k][1], r)
    for k in keys:
        print('mu_%-3s in [%.4f, %.4f]' % (k, ext[k][0], ext[k][1]))
    # the two ratios whose interplay decides Q
    print()
    mx = None
    for row in rows:
        t, n, E, terms, Z, XY, Xo, Yo, D, B = row
        if B > 0 and Xo * Yo > 0:
            r = XY / (Xo * Yo / B + D)      # needs <= 1 for Q>=0
            if mx is None or r > mx[0]:
                mx = (r, n, E, terms, t, Z, XY, Xo, Yo, D, B)
    print('max XY / (Xo*Yo/B + D) = %.6f' % mx[0])
    print('  at n=%d E=%s terms=%s t=%s ; XY=%.4g Xo=%.4g Yo=%.4g D=%.4g B=%.4g Z=%.4g'
          % (mx[1], mx[2], mx[3], mx[4], mx[5], mx[6], mx[7], mx[8], mx[9], mx[10]))


if __name__ == '__main__':
    main()
