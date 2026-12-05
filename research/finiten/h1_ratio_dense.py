"""R1960 probe: ratio H0[Q(G-e)+Q(G-f)] / (B|dQ|) on dense graphs; is the margin >= 2 universal?"""
import sys, random, itertools
import numpy as np
sys.path.insert(0, '.')
from type_engine import closure_batch
from second_shell_electrical import (delete_graph, connected, pinv_apply)
from fractions import Fraction as Fr

def forest_counts_np(n, edges):
    if len(edges) == 0:
        return [1]
    R, pc, forest, m = closure_batch(n, edges)
    cnt = np.bincount(pc[forest], minlength=m + 1).astype(np.int64)
    return [int(x) for x in cnt]

def tau2(n, edges):
    c = forest_counts_np(n, edges)
    tau = c[n - 1] if n - 1 < len(c) else 0
    t2 = c[n - 2] if n - 2 < len(c) else 0
    return tau, t2

def ratio_for(n, edges, u, v, w):
    def eidx(a, b):
        for i, (x, y) in enumerate(edges):
            if {x, y} == {a, b}:
                return i
        return None
    ie, jf = eidx(u, v), eidx(v, w)
    nd, ed = delete_graph(n, edges, ie)
    nd2, ed2 = delete_graph(nd, ed, jf - (1 if jf > ie else 0))
    if not (connected(nd, ed) and connected(nd2, ed2)):
        return None
    b_e = [Fr(0)] * n; b_e[u] += 1; b_e[v] -= 1
    b_f = [Fr(0)] * n; b_f[v] += 1; b_f[w] -= 1
    xe = pinv_apply(n, edges, b_e)
    uef = sum(b_f[i] * xe[i] for i in range(n))
    tauG, t2G = tau2(n, edges)
    tauDe, t2De = tau2(nd, ed)
    tauDf, t2Df = tau2(n, edges[:ie] + edges[ie+1:])
    tauDef, t2Def = tau2(nd2, ed2)
    if min(tauG, tauDe, tauDf, tauDef) == 0:
        return None
    QG = Fr(t2G, tauG); QDe = Fr(t2De, tauDe); QDf = Fr(t2Df, tauDf); QDef = Fr(t2Def, tauDef)
    A = Fr(tauDe) * Fr(tauDf); B = Fr(tauG) * Fr(tauDef)
    H0 = A - B
    dQ = QDe + QDf - QG - QDef
    den = B * abs(dQ)
    if den == 0 or H0 == 0:
        return None
    return float(H0 * (QDe + QDf) / den), uef

def main():
    out = []
    # complete graphs
    for n in range(4, 8):
        edges = list(itertools.combinations(range(n), 2))
        best = None
        for v in range(n):
            nb = [x for x in range(n) if x != v]
            for u, w in itertools.combinations(nb, 2):
                r = ratio_for(n, edges, u, v, w)
                if r:
                    out.append((r[0], 'K%d' % n, r[1]))
    # K_{a,b}
    for (a, b) in [(3, 3), (4, 4), (3, 4), (4, 5), (2, 6)]:
        n = a + b
        edges = [(i, a + j) for i in range(a) for j in range(b)]
        for v in range(n):
            nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
            for u, w in itertools.combinations(nb, 2):
                r = ratio_for(n, edges, u, v, w)
                if r:
                    out.append((r[0], 'K%d,%d' % (a, b), r[1]))
    # cycles and wheels
    for n in range(6, 11):
        edges = [(i, (i + 1) % n) for i in range(n)]
        for v in range(n):
            r = ratio_for(n, edges, (v - 1) % n, v, (v + 1) % n)
            if r:
                out.append((r[0], 'C%d' % n, r[1]))
    # dense random
    rng = random.Random(99)
    for _ in range(60):
        n = rng.randint(7, 8)
        allp = list(itertools.combinations(range(n), 2))
        m = rng.randint(int(0.75 * len(allp)), len(allp))
        edges = rng.sample(allp, m)
        for _ in range(6):
            v = rng.randrange(n)
            nb = sorted(set([y for (x, y) in edges if x == v] + [x for (x, y) in edges if y == v]))
            if len(nb) < 2:
                continue
            u, w = rng.sample(nb, 2)
            r = ratio_for(n, edges, u, v, w)
            if r:
                out.append((r[0], 'rand%d/%d' % (n, m), r[1]))
    out.sort()
    print('cases', len(out))
    for x in out[:12]:
        print('min-ratio %.4f  %s  u_e(f)=%s' % (x[0], x[1], x[2]))
    print('...')
    for x in out[-3:]:
        print('max-ratio %.4f  %s' % (x[0], x[1]))
    zero = sum(1 for x in out if x[2] == 0)
    print('u_e(f)=0 among these:', zero)

if __name__ == '__main__':
    main()
