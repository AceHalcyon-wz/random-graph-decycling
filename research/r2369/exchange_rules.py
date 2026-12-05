# -*- coding: utf-8 -*-
import collections
import itertools

import exchange_map as em


def run_rule(n, E, u, v, w, rule):
    m = len(E)
    forest = [x for x in range(1 << m) if em.is_forest(n, E, x)]
    cls = {}
    for mask in forest:
        c = em.comps(n, E, mask)
        uu, vv, ww = c[u], c[v], c[w]
        if uu != vv and vv != ww and uu != ww:
            cls[mask] = 'n'
        elif uu == vv and vv == ww:
            cls[mask] = 'e'
        elif uu == vv:
            cls[mask] = 'a'
        elif vv == ww:
            cls[mask] = 'b'
        else:
            cls[mask] = 'c'
    eidx = E.index((u, v))
    imgs = collections.defaultdict(list)
    for F in forest:
        if cls[F] != 'n':
            continue
        for G in forest:
            if not ((G >> eidx) & 1):
                continue
            cG = em.comps(n, E, G)
            if cG[u] != cG[w]:
                imgs[(F, G)].append((F, G))
            else:
                P = em.path_u_w(n, E, G, u, w)
                cF = em.comps(n, E, F)
                cands = [i for i in P if i != eidx and cF[E[i][0]] != cF[E[i][1]]]
                if not cands:
                    imgs[('FAIL', F, G)].append((F, G))
                    continue
                if rule == 'near_u':
                    h = cands[0]
                elif rule == 'near_w':
                    h = cands[-1]
                else:
                    h = min(cands)
                imgs[(F | 1 << h, G & ~(1 << h))].append((F, G))
    fib = max(len(x) for x in imgs.values())
    multi = sum(1 for x in imgs.values() if len(x) > 1)
    return dict(maxfib=fib, multi=multi, images=len(imgs), domain=sum(len(x) for x in imgs.values()))


cases = []
allE = [(i, j) for i in range(5) for j in range(i + 1, 5)]
for m in range(1, 8):
    for comb in itertools.combinations(allE, m):
        E = list(comb)
        if (0, 1) in E:
            cases.append(E)

for rule in ('near_w', 'near_u', 'min_idx'):
    mx = 0
    mcount = 0
    for E in cases:
        r = run_rule(5, E, 0, 1, 2, rule)
        mx = max(mx, r['maxfib'])
        if r['maxfib'] > 1:
            mcount += 1
    print(rule, 'maxfib_across_cases', mx, 'cases_with_fib_gt1', mcount, 'of', len(cases))
