"""
R1206: verification of the structural lemmas for the compensation inequality
(GAP-43/45/46).  Exact integer arithmetic, no floats.

(A) block reduction: if all four terminals lie in one block B of H, then
    N(H) := Z_{notX} Z_{notY} - Z_BAD Z  =  Z(H \ B)^2 * N(B).
(B) chord recursion (class-vector level): for e = {x,y} not in E(H),
    Z_C(H+e) = Z_C(H) + t * Gamma_C(H),
    Gamma_C(H) := #{forests F of H : x !~ y in F, merge(class(F)) = C} per edge count.
(C) 2+2 split at a cut vertex satisfies N >= 0 identically (as a class algebra).

Usage: python research/na_compensation_reduction.py
"""
import sys, itertools
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

CLASSES = ('XY', 'Xo', 'Yo', 'D', 'BAD')


def forests(n, edges):
    par = list(range(n))

    def find(a):
        while par[a] != a:
            a = par[a]
        return a

    m = len(edges)
    for k in range(0, n):
        for comb in itertools.combinations(range(m), k):
            for i in range(n):
                par[i] = i
            ok = True
            for ei in comb:
                a, b = edges[ei]
                ra, rb = find(a), find(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
            if not ok:
                continue
            yield comb, [find(i) for i in range(n)]


def class_of(comp, terms):
    u, v, a, b = terms
    X = comp[u] == comp[v]
    Y = comp[a] == comp[b]
    if X and Y:
        return 'XY'
    if X:
        return 'Xo'
    if Y:
        return 'Yo'
    cross = (comp[u] == comp[a] and comp[v] == comp[b]) or \
            (comp[u] == comp[b] and comp[v] == comp[a])
    return 'D' if cross else 'BAD'


def class_polys(n, edges, terms):
    cnt = {c: [0] * n for c in CLASSES}
    for comb, comp in forests(n, edges):
        cnt[class_of(comp, terms)][len(comb)] += 1
    return cnt


def conv(p, q, deg):
    r = [0] * (deg + 1)
    for i, pi in enumerate(p):
        if pi:
            for j, qj in enumerate(q):
                if qj and i + j <= deg:
                    r[i + j] += pi * qj
    return r


def Npoly(n, cnt):
    deg = 2 * (n - 1) + 2
    Z = [sum(cnt[c][i] for c in CLASSES) for i in range(n)]
    A = [cnt['Yo'][i] + cnt['D'][i] + cnt['BAD'][i] for i in range(n)]   # notX
    B = [cnt['Xo'][i] + cnt['D'][i] + cnt['BAD'][i] for i in range(n)]   # notY
    N = conv(A, B, deg)
    PZ = conv([c for c in cnt['BAD'][:]], Z, deg)
    return [N[i] - PZ[i] for i in range(deg + 1)]


def test_A():
    # H1 = C4 on 0..3 (terminals = all four); H2 = path 0-4-5 glued at vertex 0
    E1 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    H = E1 + [(0, 4), (4, 5)]
    terms = (0, 1, 2, 3)
    N_H = Npoly(6, class_polys(6, H, terms))
    N_B = Npoly(4, class_polys(4, E1, terms))
    Zrest = [1, 2, 1]
    exp = conv(conv(Zrest, Zrest, 4), N_B, 9)
    exp = (exp + [0] * (len(N_H) - len(exp)))[:len(N_H)]
    same = exp == N_H
    print('(A) block reduction N(H) = Z(rest)^2 N(B):', same, flush=True)
    if not same:
        print('   exp', exp, '\n   got', N_H)
    return same


def test_B():
    base = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]
    terms = (0, 1, 2, 3)
    n = 5
    cntB = class_polys(n, base, terms)
    cnt2 = class_polys(n, base + [(1, 3)], terms)
    G = {c: [0] * n for c in CLASSES}
    for comb, comp in forests(n, base):
        if comp[1] == comp[3]:
            continue
        r1, r3 = comp[1], comp[3]
        merged = [r3 if cc == r1 else cc for cc in comp]
        G[class_of(merged, terms)][len(comb)] += 1
    pred = {c: [cntB[c][i] + (G[c][i - 1] if i >= 1 else 0) for i in range(n)]
            for c in CLASSES}
    same = all(pred[c] == cnt2[c] for c in CLASSES)
    print('(B) chord recursion Z_C(H+e) = Z_C(H) + t Gamma_C:', same, flush=True)
    if not same:
        for c in CLASSES:
            if pred[c] != cnt2[c]:
                print('   mismatch', c, 'pred', pred[c], 'got', cnt2[c])
    return same


def test_C():
    # H1 = C4 on 0..3 with u=0,v=1 ; H2 = C4 on 4..7 glued so that 4 == 0
    E1 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    E2 = [(0, 5), (5, 6), (6, 7), (7, 0)]   # H2 shares vertex 0 as its cut vertex
    H = E1 + E2
    n = 8
    terms = (0, 1, 5, 6)      # u=0, v=1 in H1 ; a=5, b=6 in H2
    N = Npoly(n, class_polys(n, H, terms))
    mn = min(N)
    print('(C) 2+2 split: min coefficient of N =', mn, flush=True)
    return mn >= 0


if __name__ == '__main__':
    print('SUMMARY', test_A(), test_B(), test_C(), flush=True)
