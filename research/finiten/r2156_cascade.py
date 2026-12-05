# -*- coding: utf-8 -*-
"""R2156: cascade rule (v-arm, then w-arm) for (1,5) bad pairs, A/B-coordinate targets.

For each bad pair (F class 1, G class 5):
  1. m = median. If m == v, use the u-arm in five-cell mode (target (uv,vw)).
  2. Else try the v-arm: walk crossing edges in order, keep while acyclic, stop at the
     first edge that merges two terminal components.  Valid target if class(F') in
     {uv,vw,uw} and class(G\\A) == uw  (A/B cell (vw,uw)/(uw,uw) etc.).
  3. If the v-arm produced no terminal merge, try the w-arm: same walk; target requires
     class(F') in {vw,uw} (u !~ v) and class(G\\A) == uv.
Reports coverage and per-bucket collisions for the chosen rule.
"""
import sys
sys.path.insert(0, '.')
from r2154_armtransfer import build, cls_of, path_to, median_of
from r2154b_prefix import _comp


def arm_prefix(n, E, F, arm, acyc, terms):
    """add crossing edges of `arm` in order while acyclic; stop after first terminal merge."""
    u, v, w = terms
    A = 0
    cur = F
    merged = False
    for i in arm:
        ca = _comp(n, E, cur)
        a, b = E[i]
        if ca[a] == ca[b]:
            continue
        if not acyc[cur | (1 << i)]:
            continue
        ta = {t for t in (u, v, w) if ca[t] == ca[a]}
        tb = {t for t in (u, v, w) if ca[t] == ca[b]}
        A |= (1 << i)
        cur |= (1 << i)
        if ta and tb and ta != tb:
            merged = True
            break
    return A, merged


def run(name, n, E, u, v, w, lim=8):
    m, N, acyc, root = build(n, E)
    Fs = [x for x in range(N) if acyc[x]]
    clsm = {x: cls_of(root[x], u, v, w) for x in Fs}
    bad = cov = 0
    buckets = {}
    resid = 0
    resid_ex = []
    for F in Fs:
        if clsm[F] != '1':
            continue
        for G in Fs:
            if clsm[G] != '5':
                continue
            bad += 1
            med = median_of(n, E, G, u, v, w)
            uarm = path_to(n, E, G, u, med)
            varm = path_to(n, E, G, v, med)
            warm = path_to(n, E, G, w, med)
            img = None
            if med == v:
                A, mg = arm_prefix(n, E, F, uarm, acyc, (u,v,w))
                if mg:
                    Fp, Gp = F | A, G & ~A
                    if acyc[Fp] and acyc[Gp] and cls_of(root[Fp], u, v, w) == 'uv' \
                            and cls_of(root[Gp], u, v, w) == 'vw':
                        img = (Fp, Gp)
            if img is None:
                A, mg = arm_prefix(n, E, F, varm, acyc, (u,v,w))
                if mg:
                    Fp, Gp = F | A, G & ~A
                    if acyc[Fp] and acyc[Gp] and cls_of(root[Fp], u, v, w) in ('uv', 'vw', 'uw') \
                            and cls_of(root[Gp], u, v, w) == 'uw':
                        img = (Fp, Gp)
            if img is None:
                A, mg = arm_prefix(n, E, F, warm, acyc, (u,v,w))
                if mg:
                    Fp, Gp = F | A, G & ~A
                    if acyc[Fp] and acyc[Gp] and cls_of(root[Fp], u, v, w) in ('vw', 'uw') \
                            and cls_of(root[Gp], u, v, w) == 'uv':
                        img = (Fp, Gp)
            if img is None:
                resid += 1
                if len(resid_ex) < 5:
                    resid_ex.append(([E[i] for i in sorted([j for j in range(len(E)) if F >> j & 1])],
                                     [E[i] for i in sorted([j for j in range(len(E)) if G >> j & 1])], med == v))
                continue
            cov += 1
            mu = (F | G, F & G)
            buckets.setdefault(mu, []).append(img)
    coll = 0
    for mu, lst in buckets.items():
        seen = set()
        for im in lst:
            if im in seen:
                coll += 1
            seen.add(im)
    print(f'{name}: bad={bad} covered={cov} ({100.0 * cov / max(1, bad):.1f}%) '
          f'residual={resid} collisions={coll} buckets={len(buckets)}')
    for ex in resid_ex[:3]:
        print('   RESID F=', ex[0], 'G=', ex[1], 'm==v', ex[2])


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
