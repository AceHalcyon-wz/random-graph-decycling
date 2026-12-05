# -*- coding: utf-8 -*-
"""R2374 probe (fixed): chain move forcing the image out of Z_1.

Hard pair (w ~_G u): walk the unique u-w path P from the w end.  Maintain the
set `merged` of F-component roots already absorbed by the walk.
  - edge with both endpoints in merged: not crossing -> leave in G.
  - edge with exactly one endpoint in merged: crossing -> move into F,
    add the other root; stop as soon as absorbed root is u's or v's F-comp.
  - edge equal to e=uv: never move it (it would leave G and merge u,v).
Easy pair (w !~_G u): identity.
Guarantees (checked per pair): F' forest, u !~ v, G' contains e, w !~_G' u,
|F'|+|G'|=|F|+|G|, and F' NOT all-separated (hence image not a domain element).
"""
import collections
import itertools

import exchange_map as em


def run(n, E, u, v, w):
    m = len(E)
    forest = [x for x in range(1 << m) if em.is_forest(n, E, x)]
    cls = {}
    CF = {}
    for mask in forest:
        c = em.comps(n, E, mask)
        CF[mask] = c
        uu, vv, ww = c[u], c[v], c[w]
        cls[mask] = ('n' if (uu != vv and vv != ww and uu != ww) else
                     'e' if (uu == vv and vv == ww) else
                     'a' if uu == vv else 'b' if vv == ww else 'c')
    eidx = E.index((u, v))
    imgs = collections.defaultdict(list)
    bad = []
    stuck = 0
    for F in forest:
        if cls[F] != 'n':
            continue
        cF = CF[F]
        for G in forest:
            if not ((G >> eidx) & 1):
                continue
            cG = CF[G]
            if cG[u] != cG[w]:
                imgs[(F, G)].append((F, G))
                continue
            P = em.path_u_w(n, E, G, u, w)
            merged = {cF[w]}
            H = []
            done = False
            broke = False
            for i in reversed(P):
                a, b = E[i]
                ra, rb = cF[a], cF[b]
                ia, ib = ra in merged, rb in merged
                if ia and ib:
                    continue
                if (not ia) and (not ib):
                    broke = True
                    break
                if i == eidx:
                    broke = True
                    break
                H.append(i)
                merged.add(ra)
                merged.add(rb)
                if ra in (cF[u], cF[v]) or rb in (cF[u], cF[v]):
                    done = True
                    break
            if broke or not H:
                stuck += 1
                imgs[(F, G)].append((F, G))
                continue
            Fp, Gp = F, G
            for i in H:
                Fp |= (1 << i)
                Gp &= ~(1 << i)
            cFp = em.comps(n, E, Fp)
            cGp = em.comps(n, E, Gp)
            ok = (em.is_forest(n, E, Fp) and em.is_forest(n, E, Gp)
                  and cFp[u] != cFp[v] and ((Gp >> eidx) & 1) and cGp[u] != cGp[w]
                  and cls.get(Fp) != 'n')
            if not ok:
                bad.append((F, G, H, ok, em.is_forest(n, E, Fp), em.is_forest(n, E, Gp),
                            cFp[u] != cFp[v], ((Gp >> eidx) & 1), cGp[u] != cGp[w], cls.get(Fp)))
            imgs[(Fp, Gp)].append((F, G))
    fib = max(len(x) for x in imgs.values())
    multi = sum(1 for x in imgs.values() if len(x) > 1)
    return dict(maxfib=fib, multi=multi, images=len(imgs), domain=sum(len(x) for x in imgs.values()),
                bad=len(bad), stuck=stuck, sample=bad[:2])


cases = []
allE = [(i, j) for i in range(5) for j in range(i + 1, 5)]
for mm in range(1, 8):
    for comb in itertools.combinations(allE, mm):
        E = list(comb)
        if (0, 1) in E:
            cases.append(E)

mx = 0
mc = 0
bad = 0
stuck = 0
for E in cases:
    r = run(5, E, 0, 1, 2)
    mx = max(mx, r['maxfib'])
    mc += (r['maxfib'] > 1)
    bad += r['bad']
    stuck += r['stuck']
print('maxfib', mx, 'cases_fib>1', mc, '/', len(cases), 'bad', bad, 'stuck', stuck)
