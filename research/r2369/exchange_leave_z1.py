# -*- coding: utf-8 -*-
"""R2373 probe: can the collision be avoided by choosing h that pushes the image
out of Z_1 ?

Rule 'leave_Z1': among valid crossing edges h prefer those with F+h NOT all-separated
(i.e. F+h outside Z_1); if none, take any.
Also diagnose: for how many hard pairs does EVERY valid h keep F+h in Z_1
(these force a collision with the identity branch).
"""
import collections
import itertools

import exchange_map as em


def run(n, E, u, v, w, rule='leave_Z1'):
    m = len(E)
    forest = [x for x in range(1 << m) if em.is_forest(n, E, x)]
    cls = {}
    for mask in forest:
        c = em.comps(n, E, mask)
        uu, vv, ww = c[u], c[v], c[w]
        cls[mask] = ('n' if (uu != vv and vv != ww and uu != ww) else
                     'e' if (uu == vv and vv == ww) else
                     'a' if uu == vv else 'b' if vv == ww else 'c')
    eidx = E.index((u, v))
    imgs = collections.defaultdict(list)
    forced = 0     # hard pairs where every valid h keeps the image inside Z_1
    bad = 0
    for F in forest:
        if cls[F] != 'n':
            continue
        for G in forest:
            if not ((G >> eidx) & 1):
                continue
            cG = em.comps(n, E, G)
            cF = em.comps(n, E, F)
            if cG[u] != cG[w]:
                img = (F, G)
            else:
                P = em.path_u_w(n, E, G, u, w)
                cands = [i for i in P if i != eidx and cF[E[i][0]] != cF[E[i][1]]]
                if not cands:
                    continue
                if rule == 'leave_Z1':
                    good = [i for i in cands if cls.get(F | (1 << i)) != 'n']
                    h = good[0] if good else cands[0]
                else:
                    h = cands[-1]
                if all(cls.get(F | (1 << i)) == 'n' for i in cands):
                    forced += 1
                img = (F | (1 << h), G & ~(1 << h))
            imgs[img].append((F, G))
    fib = max(len(x) for x in imgs.values())
    multi = sum(1 for x in imgs.values() if len(x) > 1)
    return dict(maxfib=fib, multi=multi, images=len(imgs), domain=sum(len(x) for x in imgs.values()),
                forced_inside=forced)


cases = []
allE = [(i, j) for i in range(5) for j in range(i + 1, 5)]
for mm in range(1, 8):
    for comb in itertools.combinations(allE, mm):
        E = list(comb)
        if (0, 1) in E:
            cases.append(E)

for rule in ('leave_Z1', 'plain'):
    mx = 0
    mc = 0
    forced = 0
    for E in cases:
        r = run(5, E, 0, 1, 2, rule)
        mx = max(mx, r['maxfib'])
        mc += (r['maxfib'] > 1)
        forced += r['forced_inside']
    print(rule, 'maxfib', mx, 'cases_fib>1', mc, '/', len(cases), 'forced_inside_pairs', forced)
