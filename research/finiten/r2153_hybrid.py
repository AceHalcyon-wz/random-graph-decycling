# -*- coding: utf-8 -*-
"""R2153: hybrid injection test for T_c >= 0 (A/B ordered-pair coordinates).

Setup (R2137-B):  Delta = A - B  per multiset bucket mu, where
   A = {(F,G): u !~_F v  and  v !~_G w},
   B = {(F,G): F in class 1}            (u,v,w all in distinct F-components).
Net-bad pairs (not already in A) are exactly {F class 1, G class in {vw,5}}.

Hybrid map on bad pairs:
  G class 1 / uv / uw : identity      (F,G) -> (F,G)      [already in A]
  G class vw           : transpose     (F,G) -> (G,F)      [in A since u !~ v in G]
  G class 5            : path-cut      (F,G) -> (F+e,G-e), e = last F-crossing
                                        edge of the unique v-w path of G.
Claim tested: per bucket the hybrid map is injective into A.
Also reports path-cut injectivity restricted to the class-5 subfamily.
"""
import sys
from itertools import combinations

sys.path.insert(0, '.')


def build(n, E):
    m = len(E)
    N = 1 << m
    root = [[0] * n for _ in range(N)]
    acyc = [False] * N
    for msk in range(N):
        par = list(range(n))

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        ok = True
        for i in range(m):
            if msk >> i & 1:
                a, b = E[i]
                ra, rb = f(a), f(b)
                if ra == rb:
                    ok = False
                    break
                par[ra] = rb
        acyc[msk] = ok
        if ok:
            root[msk] = [f(x) for x in range(n)]
    return m, N, acyc, root


def cls_of(root_msk, u, v, w):
    x = root_msk[u] == root_msk[v]
    y = root_msk[v] == root_msk[w]
    z = root_msk[u] == root_msk[w]
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if z:
        return 'uw'
    return '1'


def vw_path(n, E, msk, v, w):
    adj = {}
    for i in range(len(E)):
        if msk >> i & 1:
            a, b = E[i]
            adj.setdefault(a, []).append((b, i))
            adj.setdefault(b, []).append((a, i))
    par = {v: (None, None)}
    st = [v]
    while st:
        x = st.pop()
        if x == w:
            break
        for (y, i) in adj.get(x, []):
            if y not in par:
                par[y] = (x, i)
                st.append(y)
    if w not in par:
        return None
    out = []
    cur = w
    while cur != v:
        p, i = par[cur]
        out.append(i)
        cur = p
    out.reverse()
    return out


def run(name, n, E, u, v, w):
    m, N, acyc, root = build(n, E)
    Fs = [msk for msk in range(N) if acyc[msk]]
    path = {msk: vw_path(n, E, msk, v, w) for msk in Fs}
    clsm = {msk: cls_of(root[msk], u, v, w) for msk in Fs}
    # ordered-pair classes restricted to forests
    bad_by_g = {'1': 0, 'uv': 0, 'uw': 0, 'vw': 0, '5': 0}
    bad_ct = 0
    img_coll = 0            # collisions among hybrid images (per bucket)
    pc_coll5 = 0            # collisions restricted to class-5 path-cut
    fail_lemma = 0
    notA = 0
    buckets = {}
    for F in Fs:
        if clsm[F] != '1':
            continue
        for G in Fs:
            cg = clsm[G]
            mu = (F | G, F & G)
            if cg in ('1', 'uv', 'uw'):
                img = (F, G)
            elif cg == 'vw':
                img = (G, F)
            else:
                P = path[G]
                if P is None:
                    continue
                rf = root[F]
                cross = [i for i in P if rf[E[i][0]] != rf[E[i][1]]]
                if not cross:
                    fail_lemma += 1
                    continue
                e = cross[-1]
                Fp = F | (1 << e)
                Gp = G & ~(1 << e)
                if not acyc[Fp] or not acyc[Gp]:
                    fail_lemma += 1
                    continue
                img = (Fp, Gp)
                # validity bookkeeping
                if clsm.get(Fp, cls_of(root[Fp], u, v, w)) == '1':
                    fail_lemma += 1
                    continue
            bad_by_g[cg] += 1
            bad_ct += 1
            # must land in A
            rf2, rg2 = root[img[0]], root[img[1]]
            inA = (rf2[u] != rf2[v]) and (rg2[v] != rg2[w])
            if not inA:
                notA += 1
            buckets.setdefault(mu, []).append((cg, img))
    # injectivity per bucket
    for mu, lst in buckets.items():
        seen = set()
        seen5 = set()
        for (cg, img) in lst:
            if img in seen:
                img_coll += 1
            seen.add(img)
            if cg == '5':
                if img in seen5:
                    pc_coll5 += 1
                seen5.add(img)
    print(f'{name}: forests={len(Fs)} bad={bad_ct} (G-class hist {bad_by_g}) '
          f'hybrid-collisions={img_coll} class5-coll={pc_coll5} '
          f'lemma-fail={fail_lemma} not-in-A={notA} buckets={len(buckets)}')


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'C7': (7, [(i, (i + 1) % 7) for i in range(7)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
        'Q3': (8, [(a, b) for a in range(8) for b in range(a + 1, 8)
                   if bin(a ^ b).count('1') == 1], (0, 1, 6)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr)
