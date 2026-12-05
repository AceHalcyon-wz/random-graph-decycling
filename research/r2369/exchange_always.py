# -*- coding: utf-8 -*-
"""R2372 follow-up: 'always exchange' variant and fibre test.

Rule:
  let C = set of edges h of G, h != e, whose endpoints lie in different
          F-components (so F+h stays a forest and keeps u !~ v)
  if w !~_G u :   if C nonempty -> exchange one h in C ; else identity
  else        :   P = unique u-w path ; C_P = edges of P with h != e and
                  endpoints in different F-components (always nonempty) -> exchange
"""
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
    bad = 0
    identity_used = 0
    for F in forest:
        if cls[F] != 'n':
            continue
        for G in forest:
            if not ((G >> eidx) & 1):
                continue
            cF = em.comps(n, E, F)
            cG = em.comps(n, E, G)
            h = None
            if cG[u] != cG[w]:
                cands = [i for i in range(m)
                         if ((G >> i) & 1) and i != eidx and cF[E[i][0]] != cF[E[i][1]]]
                h = (min(cands) if pick == 'min' else max(cands)) if cands else None
                if h is None:
                    identity_used += 1
            else:
                P = em.path_u_w(n, E, G, u, w)
                cands = [i for i in P if i != eidx and cF[E[i][0]] != cF[E[i][1]]]
                h = min(cands) if pick == 'min' else max(cands)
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
                bad=bad, identity=identity_used)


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
    idt = 0
    for E in cases:
        r = run(5, E, 0, 1, 2, pick)
        mx = max(mx, r['maxfib'])
        mc += (r['maxfib'] > 1)
        bad += r['bad']
        idt += r['identity']
    print(pick, 'maxfib', mx, 'cases_fib>1', mc, '/', len(cases), 'bad', bad, 'identity_branch', idt)
