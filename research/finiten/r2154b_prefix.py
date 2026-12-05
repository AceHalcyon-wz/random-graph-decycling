# -*- coding: utf-8 -*-
"""R2154b: minimal terminal-merging prefix on the v-arm (A/B coordinates).

Rule for a (1,5) bad pair:
  m = median of u,v,w in G.
  m != v : arm = v-arm; walk crossing edges in path order, adding them while
           acyclic, and STOP at the first edge that merges two of the three
           terminal components (that edge included).  Then class(F') has
           exactly two terminals merged, and G' has class uw (R2139-A).
  m == v : arm = u-arm, same rule; require class(F') = uv (then cell (uv,vw)).
Reports validity + collisions per bucket.
"""
import sys
sys.path.insert(0, '.')
from r2154_armtransfer import build, cls_of, path_to, median_of


ART = {'uw', 'uv', 'vw'}


def run(name, n, E, u, v, w, verbose=False):
    m, N, acyc, root = build(n, E)
    Fs = [x for x in range(N) if acyc[x]]
    clsm = {x: cls_of(root[x], u, v, w) for x in Fs}
    bad = valid = badcell = 0
    coll = 0
    buckets = {}
    for F in Fs:
        if clsm[F] != '1':
            continue
        for G in Fs:
            if clsm[G] != '5':
                continue
            bad += 1
            med = median_of(n, E, G, u, v, w)
            arm = path_to(n, E, G, v, med) if med != v else path_to(n, E, G, u, med)
            rf = root[F]
            A = 0
            cur = F
            for i in arm:
                if rf[E[i][0]] == rf[E[i][1]]:
                    continue
                if not acyc[cur | (1 << i)]:
                    continue
                # would this edge merge two terminal components?
                r0 = root[cur] if cur != F else rf
                if cur != F:
                    # need components of cur: recompute via union-find is costly; use mask root
                    pass
                comp = _comp(n, E, cur)
                a, b = E[i]
                ta = [t for t in (u, v, w) if comp[t] == comp[a]]
                tb = [t for t in (u, v, w) if comp[t] == comp[b]]
                merged_terminal = bool(ta) and bool(tb) and ta != tb
                A |= (1 << i)
                cur |= (1 << i)
                if merged_terminal:
                    break
            Fp = F | A
            Gp = G & ~A
            if not acyc[Fp] or not acyc[Gp]:
                badcell += 1
                continue
            cf = cls_of(root[Fp], u, v, w)
            cg = cls_of(root[Gp], u, v, w)
            if med == v:
                ok = (cf == 'uv' and cg == 'vw')
            else:
                ok = (cf in ART and cg == 'uw')
            if ok:
                valid += 1
                mu = (F | G, F & G)
                buckets.setdefault(mu, []).append((Fp, Gp))
            else:
                badcell += 1
                if verbose and badcell <= 6:
                    print('   badcell', cf, cg, 'm==v', med == v,
                          'A', bin(A).count('1'))
    for mu, lst in buckets.items():
        seen = set()
        for img in lst:
            if img in seen:
                coll += 1
            seen.add(img)
    print(f'{name}: bad(1,5)={bad} valid={valid} badcell={badcell} collisions={coll} '
          f'buckets={len(buckets)}')


def _comp(n, E, msk):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for i in range(len(E)):
        if msk >> i & 1:
            a, b = E[i]
            ra, rb = f(a), f(b)
            if ra != rb:
                par[ra] = rb
    return [f(x) for x in range(n)]


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr, verbose=True)
