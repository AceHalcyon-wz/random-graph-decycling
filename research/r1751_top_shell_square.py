# -*- coding: utf-8 -*-
"""R1751: top shell of the adjacent-pair Delta.

For e=uv, f=vw adjacent and E0 = E\\{e,f} (connected, so all top degrees are
attained), the leading coefficient of Delta_ef = z10 z01 - z00 z11 is

    [t^{2n-4}] Delta = z10[n-2]*z01[n-2] - z00[n-1]*A[n-3],

i.e. (2-forests separating u from v) * (2-forests separating v from w)
     - (spanning trees of E0) * (3-forests separating u,v,w).

For DISJOINT pairs the same coefficient equals tau^2 * TI^2 = (tau*TI)^2, a
perfect square (R1210 / R1551-E).  This script tests whether the adjacent-pair
top coefficient is also always a perfect square, and records the square root
together with candidate electrical quantities (tree numbers of E0, of
contractions, transfer impedances).

usage: python research/r1751_top_shell_square.py [budget]
"""
from __future__ import annotations
import io, json, math, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r1749_vertex_atoms as R
from r1748_coeff_kahn import polymul

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'finiten')


def counts(n, es, e, f):
    """coefficients of z00,z10,z01,z11 by brute force forest enumeration."""
    rest = [i for i in range(len(es)) if i not in (e, f)]
    sub = [es[i] for i in rest]
    m = len(rest)
    z = [[0] * (m + 1) for _ in range(4)]
    for fs in R.forest_enum(n, sub):
        k = len(fs)
        lab = R.comps_of(n, sub, fs)
        eadd = lab[es[e][0]] != lab[es[e][1]]
        fadd = lab[es[f][0]] != lab[es[f][1]]
        both = False
        if eadd and fadd:
            par = list(range(n))

            def find(x):
                while par[x] != x:
                    x = par[x]
                return x
            for i in fs:
                a, b = sub[i]
                ra, rb = find(a), find(b)
                if ra != rb:
                    par[ra] = rb
            a, b = es[e]
            par[find(a)] = find(b)
            both = find(es[f][0]) != find(es[f][1])
        z[0][k] += 1
        if eadd:
            z[1][k] += 1
        if fadd:
            z[2][k] += 1
        if both:
            z[3][k] += 1
    return z


def spanning_trees(n, es, skip=None):
    """number of spanning trees of the multigraph (edges in `es`, minus skip)."""
    if n == 1:
        return 1
    par = list(range(n))

    def find(x):
        while par[x] != x:
            x = par[x]
        return x
    for i, (a, b) in enumerate(es):
        if skip is not None and i in skip:
            continue
        ra, rb = find(a), find(b)
        if ra != rb:
            par[ra] = rb
    if len({find(x) for x in range(n)}) != 1:
        return 0
    # Kirchhoff
    L = [[0.0] * (n - 1) for _ in range(n - 1)]
    for i, (a, b) in enumerate(es):
        if skip is not None and i in skip:
            continue
        for (x, y) in ((a, b), (b, a)):
            if x < n - 1:
                L[x][x] += 1.0
            if x < n - 1 and y < n - 1:
                L[x][y] -= 1.0
    # determinant by elimination
    det = 1.0
    M = [row[:] for row in L]
    for i in range(n - 1):
        p = max(range(i, n - 1), key=lambda r: abs(M[r][i]))
        if abs(M[p][i]) < 1e-9:
            return 0
        if p != i:
            M[i], M[p] = M[p], M[i]
            det = -det
        det *= M[i][i]
        inv = 1.0 / M[i][i]
        for r in range(i + 1, n - 1):
            f = M[r][i] * inv
            if f:
                for c in range(i, n - 1):
                    M[r][c] -= f * M[i][c]
    return int(round(det))


def is_square(x):
    if x < 0:
        return None
    r = int(round(math.isqrt(x)))
    return r if r * r == x else None


def analyse(tag, n, es, rep, maxpairs=400):
    m = len(es)
    pairs = [(a, b) for a in range(m) for b in range(a + 1, m)]
    if len(pairs) > maxpairs:
        pairs = pairs[:maxpairs]
    for (e, f) in pairs:
        z = counts(n, es, e, f)
        d = R.ptrim(R.psub(polymul(z[1], z[2]), polymul(z[0], z[3])))
        deg = len(d) - 1
        if deg != 2 * n - 4:
            rep['degenerate'] = rep.get('degenerate', 0) + 1
            continue
        top = d[deg]
        root = is_square(top)
        o = R.orient(es, e, f)
        adj = o is not None
        tau0 = spanning_trees(n, es, skip=(e, f))
        rep['rows'].append(dict(tag=tag, n=n, m=m, e=e, f=f, adj=adj, top=top,
                                root=root, tau_E0=tau0))
        if adj:
            rep['adj'] += 1
            if root is not None:
                rep['adj_square'] += 1
            else:
                rep['adj_fail'].append(dict(tag=tag, n=n, edges=[list(x) for x in es],
                                            e=e, f=f, top=top))
        else:
            rep['dis'] += 1
            if root is not None:
                rep['dis_square'] += 1
            else:
                rep['dis_fail'].append(dict(tag=tag, n=n, edges=[list(x) for x in es],
                                            e=e, f=f, top=top))


def main():
    budget = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    rng = random.Random(20261028)
    rep = dict(rows=[], adj=0, adj_square=0, adj_fail=[], dis=0, dis_square=0,
               dis_fail=[])
    fams = []
    fams.append(('K4', 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]))
    fams.append(('K5', 5, [(i, j) for i in range(5) for j in range(i + 1, 5)]))
    fams.append(('K33',) + R.complete_bipartite(3, 3))
    fams.append(('K34',) + R.complete_bipartite(3, 4))
    fams.append(('K44',) + R.complete_bipartite(4, 4))
    fams.append(('Petersen', 10, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5),
                                  (1, 6), (2, 7), (3, 8), (4, 9), (5, 7), (7, 9),
                                  (9, 6), (6, 8), (8, 5)]))
    fams.append(('Q3', 8, [(i, i ^ 1) for i in range(8)] + [(i, i ^ 2) for i in range(8)] +
                 [(i, i ^ 4) for i in range(8)]))
    fams.append(('W4', 5, [(0, i) for i in range(1, 5)] + [(1, 2), (2, 3), (3, 4), (4, 1)]))
    for r in (2, 3):
        fams.append(('K4chain%d' % r,) + R.k4_chain(r))
    for r in (2, 3):
        fams.append(('diamond%d' % r,) + R.diamond_chain(r))
    for abc in ((2, 2, 2), (2, 3, 4), (3, 3, 3), (2, 2, 4)):
        fams.append(('theta%d%d%d' % abc,) + R.theta(*abc))
    fams.append(('C6', 6, [(i, (i + 1) % 6) for i in range(6)]))
    fams.append(('C8', 8, [(i, (i + 1) % 8) for i in range(8)]))
    fams.append(('C10', 10, [(i, (i + 1) % 10) for i in range(10)]))
    for (nn, mm) in ((7, 11), (8, 12), (9, 13), (10, 14)):
        for _ in range(budget // 10):
            fams.append(('rand%d_%d' % (nn, mm), nn, R.random_graph(nn, mm, rng)))
    for (tag, n, es) in fams:
        analyse(tag, n, es, rep, maxpairs=120)
        print('  %-12s n=%2d m=%2d  adj=%d  dis=%d' % (tag, n, len(es),
              sum(1 for r in rep['rows'] if r['tag'] == tag and r['adj']),
              sum(1 for r in rep['rows'] if r['tag'] == tag and not r['adj'])), flush=True)
    print('\n[TOP] adjacent %d/%d squares ; disjoint %d/%d squares'
          % (rep['adj_square'], rep['adj'], rep['dis_square'], rep['dis']))
    if rep['adj_fail'][:3]:
        print('adjacent non-square examples:', rep['adj_fail'][:3])
    io.open(os.path.join(OUT, 'r1751_top_shell.json'), 'w').write(
        json.dumps(rep, indent=1))


if __name__ == '__main__':
    main()
