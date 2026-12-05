# -*- coding: utf-8 -*-
"""R1731: independent (second-implementation) collision gate for R1725-B.

The R1725-B identity  Delta_ef(N) = A_H(e) A_M(f)  was verified with one engine
(DFS + rollback DSU).  Here everything is recomputed with a *different* engine:
full 2^m bitmask enumeration, forest test by BFS component count (|A| == n - c),
connectivity test by BFS labels, and derivatives via the explicit "edge forced"
sums.  No DSU, no recursion.
"""
from __future__ import annotations
import itertools, json, os, random, sys
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def bfs_lab(n, edges, mask):
    """returns (labels, is_forest) with labels = BFS component id per vertex."""
    adj = [[] for _ in range(n)]
    cnt = 0
    for i, (u, v) in enumerate(edges):
        if mask >> i & 1:
            adj[u].append(v)
            adj[v].append(u)
            cnt += 1
    lab = [-1] * n
    c = 0
    for s0 in range(n):
        if lab[s0] < 0:
            lab[s0] = c
            st = [s0]
            while st:
                x = st.pop()
                for y in adj[x]:
                    if lab[y] < 0:
                        lab[y] = c
                        st.append(y)
            c += 1
    return lab, (cnt == n - c)


def sums(n, edges, s, t, mark, forbid=()):
    """Return (Z, Zc, dZ_mark, dZc_mark) at the uniform-t polynomial level? -> values.
    Here we return *polynomials* in t as coefficient lists, exact."""
    m = len(edges)
    Z = [0] * (m + 1)
    Zc = [0] * (m + 1)
    Zm = [0] * (m + 1)
    Zcm = [0] * (m + 1)
    for mask in range(1 << m):
        if any(mask >> i & 1 for i in forbid):
            continue
        lab, ok = bfs_lab(n, edges, mask)
        if not ok:
            continue
        k = bin(mask).count('1')
        Z[k] += 1
        conn = lab[s] == lab[t]
        if conn:
            Zc[k] += 1
        if mask >> mark & 1:
            Zm[k - 1] += 1
            if conn:
                Zcm[k - 1] += 1
    return Z, Zc, Zm, Zcm


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    r[i + j] += x * y
    return r


def psub(a, b):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] -= x
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def ptrim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def delta_bf(n, edges, e, f):
    m = len(edges)
    z00 = [0] * (m + 1)
    z10 = [0] * (m + 1)
    z01 = [0] * (m + 1)
    z11 = [0] * (m + 1)
    for mask in range(1 << m):
        if mask >> e & 1 or mask >> f & 1:
            continue
        lab, ok = bfs_lab(n, edges, mask)
        if not ok:
            continue
        k = bin(mask).count('1')
        z00[k] += 1
        # F u e forest ?
        lab2, ok2 = bfs_lab(n, edges, mask | (1 << e))
        if ok2:
            z10[k] += 1
        lab3, ok3 = bfs_lab(n, edges, mask | (1 << f))
        if ok3:
            z01[k] += 1
        if ok2 and ok3:
            _, ok4 = bfs_lab(n, edges, mask | (1 << e) | (1 << f))
            if ok4:
                z11[k] += 1
    return ptrim(psub(pmul(z10, z01), pmul(z00, z11)))


def A_bf(n, edges, g, s, t):
    Z, Zc, Zm, Zcm = sums(n, edges, s, t, g)
    Zd = ptrim(psub(Z, Zc))
    Zd_m = ptrim(psub(Zm, Zcm))
    return ptrim(psub(pmul(Zd, Zcm), pmul(Zc, Zd_m)))


def main():
    rng = random.Random(31337)
    bad = tot = 0
    for _ in range(20):
        nH, nM = rng.randint(3, 5), rng.randint(3, 4)
        EH = [(i, i + 1) for i in range(nH - 1)]
        while len(EH) < min(nH + 1, 6):
            u, v = rng.randrange(nH), rng.randrange(nH)
            if u != v:
                EH.append((min(u, v), max(u, v)))
        EM = [(i, i + 1) for i in range(nM - 1)]
        while len(EM) < min(nM + 1, 5):
            u, v = rng.randrange(nM), rng.randrange(nM)
            if u != v:
                EM.append((min(u, v), max(u, v)))
        if len(EH) < 2:
            continue
        remap = {0: 0, 1: 1}
        for v in range(2, nM):
            remap[v] = nH + v - 2
        nN = nH + max(0, nM - 2)
        EN = list(EH) + [(remap[u], remap[v]) for u, v in EM]
        if len(EN) > 11:
            continue
        e = rng.randrange(len(EH))
        fl = rng.randrange(len(EM))
        f = len(EH) + fl
        D = delta_bf(nN, EN, e, f)
        AH = A_bf(nH, EH, e, 0, 1)
        AM = A_bf(nM, EM, fl, 0, 1)
        pred = ptrim(pmul(AH, AM))
        tot += 1
        if ptrim(D) != pred:
            bad += 1
            print('INDEP FAIL nH=%d nM=%d e=%d f=%d\n  D=%s\n  AH*AM=%s'
                  % (nH, nM, e, f, ptrim(D), pred))
        if any(c < 0 for c in ptrim(D)):
            print('  NEG', nH, nM, e, f, ptrim(D))
    print('R1731 independent collision gate (bitmask + BFS): %d failures / %d' % (bad, tot))
    os.makedirs(OUT, exist_ok=True)
    json.dump(dict(bad=bad, tot=tot), open(os.path.join(OUT, 'r1731_indep.json'), 'w'))


if __name__ == '__main__':
    main()
