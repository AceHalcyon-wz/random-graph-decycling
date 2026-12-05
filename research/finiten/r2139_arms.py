# -*- coding: utf-8 -*-
"""R2139-A: are minimal five-cell moves always contained in ONE arm of the Steiner tree?

For Q3 triples: for each (1,5) bad pair with minimal width >= 2, compute the median/arms
of G (u-v-w Steiner tree) and test whether some minimal A lies inside a single arm.
Also verify the width-3 extremal case equals the whole u-arm.
"""
import sys
from itertools import combinations
sys.path.insert(0, '.')

GOOD = {frozenset(('1', 'uw')): 1, frozenset(('uv', 'vw')): 1, frozenset(('uv', 'uw')): 1,
        frozenset(('vw', 'uw')): 1, frozenset(('uw', 'uw')): 1}


def acyclic(n, E, S):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in S:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra == rb:
            return False
        par[ra] = rb
    return True


def cls_of(n, E, F, u, v, w):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in F:
        a, b = E[i]
        ra, rb = f(a), f(b)
        if ra != rb:
            par[ra] = rb
    x = f(u) == f(v)
    y = f(v) == f(w)
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if f(u) == f(w):
        return 'uw'
    return '1'


def forests(n, E):
    return [frozenset(S) for r in range(len(E) + 1)
            for S in combinations(range(len(E)), r) if acyclic(n, E, S)]


def path_edges(n, E, G, s, t):
    adj = {}
    for i in G:
        a, b = E[i]
        adj.setdefault(a, []).append((b, i))
        adj.setdefault(b, []).append((a, i))
    par = {s: (None, None)}
    st = [s]
    while st:
        x = st.pop()
        for (y, i) in adj.get(x, []):
            if y not in par:
                par[y] = (x, i)
                st.append(y)
    if t not in par:
        return None
    out = []
    cur = t
    while cur != s:
        p, i = par[cur]
        out.append(i)
        cur = p
    return out


def arms_of(n, E, G, u, v, w):
    puv = path_edges(n, E, G, u, v)
    pvw = path_edges(n, E, G, v, w)
    puw = path_edges(n, E, G, u, w)
    if not (puv and pvw and puw):
        return None
    vs = {}
    for (a, b) in ((u, v), (v, w), (u, w)):
        pe = path_edges(n, E, G, a, b)
        vv = {a, b}
        for i in pe:
            vv.add(E[i][0])
            vv.add(E[i][1])
        vs[(a, b)] = vv
    common = vs[(u, v)] & vs[(v, w)] & vs[(u, w)]
    if len(common) != 1:
        return None
    m = list(common)[0]
    return m, {t: frozenset(path_edges(n, E, G, m, t) or []) for t in (u, v, w)}


def good_cell(cA, cB):
    if cA == cB == 'uw':
        return True
    return cA != cB and frozenset((cA, cB)) in GOOD


def run(name, n, E, u, v, w):
    Fs = forests(n, E)
    cls = {F: cls_of(n, E, F, u, v, w) for F in Fs}
    st = dict(bad=0, need2=0, inone=0, notinone=0, wholearm=0, examples=[])
    for F in Fs:
        if cls[F] != '1':
            continue
        for G in Fs:
            if cls[G] != '5':
                continue
            pool = sorted(G - F)
            best = None
            bestsets = []
            for k in range(1, 4):
                if k > len(pool):
                    break
                hit = []
                for A in combinations(pool, k):
                    A = frozenset(A)
                    if not acyclic(n, E, F | A):
                        continue
                    if good_cell(cls_of(n, E, F | A, u, v, w), cls_of(n, E, G - A, u, v, w)):
                        hit.append(A)
                if hit:
                    best = k
                    bestsets = hit
                    break
            st['bad'] += 1
            if best is None or best < 2:
                continue
            st['need2'] += 1
            ad = arms_of(n, E, G, u, v, w)
            if ad is None:
                continue
            m, arms = ad
            inone = False
            whole = False
            for A in bestsets:
                if any(A <= arr for arr in arms.values()):
                    inone = True
                if m == v and A == arms[u]:
                    whole = True
            st['inone'] += 1 if inone else 0
            st['notinone'] += 0 if inone else 1
            st['wholearm'] += 1 if whole else 0
            if not inone and len(st['examples']) < 3:
                st['examples'].append(([E[i] for i in sorted(F)], [E[i] for i in sorted(G)],
                                       [[E[i] for i in sorted(A)] for A in bestsets[:2]]))
    print(f'{name}: bad={st["bad"]} minwidth>=2={st["need2"]} in-one-arm={st["inone"]} '
          f'not-in-one-arm={st["notinone"]} whole-u-arm={st["wholearm"]}')
    for e in st['examples']:
        print('   OUTSIDE:', e)


if __name__ == '__main__':
    Q3 = (8, [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4),
              (0, 4), (1, 5), (2, 6), (3, 7)])
    for t in [(0, 1, 6), (0, 2, 4)]:
        run(f'Q3{t}', 8, Q3[1], *t)
