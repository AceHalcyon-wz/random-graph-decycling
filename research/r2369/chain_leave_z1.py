# -*- coding: utf-8 -*-
"""R2374 probe: chain move that forces the image out of Z_1.

Hard pairs only (w ~_G u).  Walk the u-w path P from the w end; move every
crossing edge of P (relative to the current F-merge) into F, stopping at the
first moment the walk's component merges with u's or v's F-component.
Then  F' = F + H  with w ~_F' u  (or w ~_F' v)  =>  F' NOT all-separated =>
F' not in Z_1 => the image is not a domain element (no identity collision).
Validity: every moved edge merges two distinct current components (forest ok),
u !~ v is preserved (v-comp untouched if we stop at u-comp; and we stop before
merging u with v), e is never moved (see note), e stays in G'.
Easy pairs (w !~_G u): identity.

Output: fibre statistics over the 466-case sweep.
"""
import collections
import itertools

import exchange_map as em


def run(n, E, u, v, w):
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
    blocked = 0
    for F in forest:
        if cls[F] != 'n':
            continue
        for G in forest:
            if not ((G >> eidx) & 1):
                continue
            cF = em.comps(n, E, F)
            cG = em.comps(n, E, G)
            if cG[u] != cG[w]:
                img = (F, G)
                imgs[img].append((F, G))
                continue
            P = em.path_u_w(n, E, G, u, w)          # edges from u to w
            # walk from w end
            merged = {cF[w]}
            target = {cF[u], cF[v]}
            H = []
            done = False
            for i in reversed(P):
                if i == eidx:
                    continue                      # never move e
                a, b = E[i]
                ca, cb = cF[a], cF[b]
                # current component labels after previous merges
                ra = None
                rb = None
                for comp in merged:
                    if a in comp_set(n, E, F, comp):
                        ra = comp
                    if b in comp_set(n, E, F, comp):
                        rb = comp
                if ra is None or rb is None:
                    blocked += 1
                    done = False
                    break
                if ra == rb:
                    continue                      # non-crossing, keep it in G
                H.append(i)
                merged.add(ra)
                merged.add(rb)
                if (cF[u] in (ra, rb) and cF[v] in (ra, rb)) or \
                   (cF[u] in (ra, rb)) or (cF[v] in (ra, rb)):
                    done = True
                    break
            if not H or not done:
                bad += 1
                img = (F, G)                      # fallback (should be rare)
                imgs[img].append((F, G))
                continue
            Fp = F
            Gp = G
            for i in H:
                Fp |= (1 << i)
                Gp &= ~(1 << i)
            cFp = em.comps(n, E, Fp)
            cGp = em.comps(n, E, Gp)
            ok = (em.is_forest(n, E, Fp) and em.is_forest(n, E, Gp)
                  and cFp[u] != cFp[v] and ((Gp >> eidx) & 1) and cGp[u] != cGp[w]
                  and cls.get(Fp) != 'n')
            if not ok:
                bad += 1
            imgs[(Fp, Gp)].append((F, G))
    fib = max(len(x) for x in imgs.values())
    multi = sum(1 for x in imgs.values() if len(x) > 1)
    return dict(maxfib=fib, multi=multi, images=len(imgs), domain=sum(len(x) for x in imgs.values()),
                bad=bad, blocked=blocked)


def comp_set(n, E, F, root):
    return {x for x in range(n) if em.comps(n, E, F)[x] == root}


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
blocked = 0
for E in cases:
    r = run(5, E, 0, 1, 2)
    mx = max(mx, r['maxfib'])
    mc += (r['maxfib'] > 1)
    bad += r['bad']
    blocked += r['blocked']
print('maxfib', mx, 'cases_fib>1', mc, '/', len(cases), 'bad', bad, 'blocked', blocked)
