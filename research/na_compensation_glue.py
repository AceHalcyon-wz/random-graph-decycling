"""
R1206: gluing reduction for the compensation inequality, exact verification.

H = H1 u H2 with H1 cap H2 = {c} (single cut vertex).  Terminals u,v,a,b.

(a) all four terminals in H1:      N(H) = Z(H2)^2 * N(H1)
(b) 2+2 split (u,v in H1; a,b in H2):
        N(H) = z_{notX & u~c & v~c}(H1) * z_{notY & a~c & b~c}(H2) * Z(H1) Z(H2)
(c) 3+1 split (u,v,a in H1; b in H2):
        N(H) = Z(H2) * z_{c~b}(H2) * N(H1 ; terminals u,v,a,c)

Usage: python research/na_compensation_glue.py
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


def cond_poly(n, edges, pred, deg):
    """Mass polynomial of forests satisfying pred(comp)."""
    out = [0] * (deg + 1)
    for comb, comp in forests(n, edges):
        if pred(comp):
            out[len(comb)] += 1
    return out


def conv(p, q, deg):
    r = [0] * (deg + 1)
    for i, pi in enumerate(p):
        if pi:
            for j, qj in enumerate(q):
                if qj and i + j <= deg:
                    r[i + j] += pi * qj
    return r


def Npoly(n, edges, terms, deg):
    cnt = class_polys(n, edges, terms)
    Z = [sum(cnt[c][i] for c in CLASSES) for i in range(n)]
    A = [cnt['Yo'][i] + cnt['D'][i] + cnt['BAD'][i] for i in range(n)]   # notX
    B = [cnt['Xo'][i] + cnt['D'][i] + cnt['BAD'][i] for i in range(n)]   # notY
    N = conv(A, B, deg)
    PZ = conv(cnt['BAD'][:], Z, deg)
    return [N[i] - PZ[i] for i in range(deg + 1)], Z


def trim(p, deg):
    return (p + [0] * (deg + 1 - len(p)))[:deg + 1]


def main():
    ok_all = True
    # ---------- (c) 3+1 split ----------
    # H1 = C4 on 0,1,2,3 (u=0,v=1,a=2,c=3);  H2 = triangle 3,4,5 (b=5)
    H1 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    H2 = [(3, 4), (4, 5), (5, 3)]
    H = H1 + H2
    nH, nH1, nH2 = 6, 4, 3
    terms = (0, 1, 2, 5)          # u,v,a in H1 ; b in H2
    deg = 2 * (nH - 1)
    NH, ZH = Npoly(nH, H, terms, deg)
    N1, Z1 = Npoly(nH1, H1, (0, 1, 2, 3), deg)      # terminals u,v,a,c
    # H2 side: c = 3 (local), b = 5 (local); relabel to 0,1,2 for H2 forests
    E2 = [(0, 1), (1, 2), (2, 0)]
    Z2 = cond_poly(nH2, E2, lambda c: True, deg)
    z2_cb = cond_poly(nH2, E2, lambda c: c[0] == c[2], deg)   # 0 = c, 2 = b
    pred = conv(conv(Z2, z2_cb, deg), trim(N1, deg), deg)
    same = trim(pred, deg) == trim(NH, deg)
    print('(c) 3+1 split  N(H) = Z(H2)*z_{c~b}(H2)*N(H1; u,v,a,c):', same, flush=True)
    if not same:
        print('   pred', trim(pred, deg)[:6], '\n   got ', trim(NH, deg)[:6])
    ok_all &= same

    # ---------- (b) 2+2 split ----------
    # H1 = C4 on 0,1,2,3 with u=0,v=1,c=2 ; H2 = C4 on 2,4,5,6 with a=4,b=5,c=2
    H1b = [(0, 1), (1, 2), (2, 3), (3, 0)]
    H2b = [(2, 4), (4, 5), (5, 6), (6, 2)]
    Hb = H1b + H2b
    nHb = 7
    terms_b = (0, 1, 4, 5)
    degb = 2 * (nHb - 1)
    NHb, _ = Npoly(nHb, Hb, terms_b, degb)
    # local copies: H1 local = 0,1,3,2 -> keep global labels but run on subgraph
    p1 = cond_poly(4, [(0, 1), (1, 2), (2, 3), (3, 0)],
                   lambda c: c[0] != c[1] and c[0] == c[2] and c[1] == c[2], degb)
    # local H2 on 4,5,6 with c = 2 (shared): build local index list [2,4,5,6]
    loc = [2, 4, 5, 6]
    m2 = [[loc.index(x), loc.index(y)] for (x, y) in H2b]
    q2 = cond_poly(4, m2, lambda c: c[1] != c[2] and c[0] == c[1] and c[0] == c[2], degb)
    Z1b = cond_poly(4, [(0, 1), (1, 2), (2, 3), (3, 0)], lambda c: True, degb)
    Z2b = cond_poly(4, m2, lambda c: True, degb)
    predb = conv(conv(conv(p1, q2, degb), Z1b, degb), Z2b, degb)
    sameb = trim(predb, degb) == trim(NHb, degb)
    print('(b) 2+2 split  N(H) = p1*q2*Z1*Z2:', sameb, flush=True)
    if not sameb:
        print('   pred', trim(predb, degb)[:6], '\n   got ', trim(NHb, degb)[:6])
    ok_all &= sameb

    print('SUMMARY', ok_all, flush=True)


if __name__ == '__main__':
    main()
