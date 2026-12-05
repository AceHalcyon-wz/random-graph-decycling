# -*- coding: utf-8 -*-
"""R2372 follow-up 2: always-exchange restricted to h that does not merge the
u-component with the v-component of F (this keeps u !~ v valid)."""
import collections
import itertools

import exchange_map as em


def run(n, E, u, v, w, pick='min'):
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
    bad = 0
    ident = 0
    for F in forest:
        if cls[F] != 'n':
            continue
        for G in forest:
            if not ((G >> eidx) & 1):
                continue
            cF = em.comps(n, E, F)
            cu, cv = cF[u], cF[v]
            cands = []
            for i in range(m):
                if not ((G >> i) & 1) or i == eidx:
                    continue
                a, b = E[i]
                ca, cb = cF[a], cF[b]
                if ca == cb:
                    continue
                if (ca == cu and cb == cv) or (ca == cv and cb == cu):
                    continue
                cands.append(i)
            cG = em.comps(n, E, G)
            if cG[u] != cG[w]:
                h = (min(cands) if pick == 'min' else max(cands)) if cands else None
                if h is None:
                    ident += 1
            else:
                P = em.path_u_w(n, E, G, u, w)
                sub = [i for i in P if i != eidx and cF[E[i][0]] != cF[E[i][1]]]
                h = min(sub) if pick == 'min' else max(sub)
            if h is None:
                img = (F, G)
            else:
                img = (F | (1 << h), G & ~(1 << h))
                Fp, Gp = img
                cFp = em.comps(n, E, Fp)
                cGp = em.comps(n, E, Gp)
                if not (em.is_forest(n, E, Fp) and em.is_forest(n, E, Gp)
                        and cFp[u] != cFp[v] and ((Gp >> eidx) & 1) and cGp[u] != cGp[w]):
                    bad += 1
            imgs[img].append((F, G))
    fib = max(len(x) for x in imgs.values())
    multi = sum(1 for x in imgs.values() if len(x) > 1)
    return dict(maxfib=fib, multi=multi, images=len(imgs), domain=sum(len(x) for x in imgs.values()),
                bad=bad, ident=ident)


cases = []
allE = [(i, j) for i in range(5) for j in range(i + 1, 5)]
for mm in range(1, 8):
    for comb in itertools.combinations(allE, mm):
        E = list(comb)
        if (0, 1) in E:
            cases.append(E)

for pick in ('min', 'max'):
    mx = 0
    mc = 0
    bad = 0
    ident = 0
    for E in cases:
        r = run(5, E, 0, 1, 2, pick)
        mx = max(mx, r['maxfib'])
        mc += (r['maxfib'] > 1)
        bad += r['bad']
        ident += r['ident']
    print(pick, 'maxfib', mx, 'cases_fib>1', mc, '/', len(cases), 'bad', bad, 'identity', ident)
