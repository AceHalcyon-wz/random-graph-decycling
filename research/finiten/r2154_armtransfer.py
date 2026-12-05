# -*- coding: utf-8 -*-
"""R2154: whole-arm transfer map for the (1,5) bad cell, injectivity test.

For a bad pair (F,G) with class(F)=1, class(G)=5:
  m = median of u,v,w in G (Steiner point).
  A = the F-crossing edges of the v-arm (path v..m), taken greedily from v,
      keeping F cup A acyclic (maximal acyclic prefix).
  image = (F cup A, G \\ A).
If instead m == v: use the u-arm (R2139-A(ii)); image must have class(F')=uv.
Reports: validity (target cell in positive set), collisions per bucket, and
injectivity restricted to m != v / m == v.
"""
import sys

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


def cls_of(r, u, v, w):
    x = r[u] == r[v]
    y = r[v] == r[w]
    z = r[u] == r[w]
    if x and y:
        return '5'
    if x:
        return 'uv'
    if y:
        return 'vw'
    if z:
        return 'uw'
    return '1'


def path_to(n, E, msk, src, dst):
    adj = {}
    for i in range(len(E)):
        if msk >> i & 1:
            a, b = E[i]
            adj.setdefault(a, []).append((b, i))
            adj.setdefault(b, []).append((a, i))
    par = {src: (None, None)}
    st = [src]
    while st:
        x = st.pop()
        if x == dst:
            break
        for (y, i) in adj.get(x, []):
            if y not in par:
                par[y] = (x, i)
                st.append(y)
    if dst not in par:
        return None
    out = []
    cur = dst
    while cur != src:
        p, i = par[cur]
        out.append(i)
        cur = p
    out.reverse()
    return out


def median_of(n, E, msk, u, v, w):
    puv = path_to(n, E, msk, u, v)
    puw = path_to(n, E, msk, u, w)
    pvw = path_to(n, E, msk, v, w)
    if puv is None or puw is None or pvw is None:
        return None
    # median = the vertex at maximal distance from u that lies on both paths, i.e.
    # walk from u along puv and record vertices; the last vertex common with puw.
    def verts(path, src):
        out = [src]
        cur = src
        for i in path:
            a, b = E[i]
            cur = b if a == cur else a
            out.append(cur)
        return out
    vu = verts(puv, u)
    wu = verts(puw, u)
    wv = verts(pvw, v)
    s1 = set(vu) & set(wu)
    s2 = set(vu) & set(wv)
    s3 = set(wu) & set(wv)
    common = s1 & s2 & s3
    if not common:
        return None
    # median is the unique common vertex of the three pairwise paths
    return list(common)[0]


POS = {('1', 'uw'), ('uv', 'vw'), ('uv', 'uw'), ('vw', 'uw'), ('uw', 'uw')}


def run(name, n, E, u, v, w, verbose=False):
    m, N, acyc, root = build(n, E)
    Fs = [x for x in range(N) if acyc[x]]
    clsm = {x: cls_of(root[x], u, v, w) for x in Fs}
    bad = 0
    valid = 0
    nocyc = 0
    badcell = 0
    coll = 0
    buckets = {}
    mneq = 0
    for F in Fs:
        if clsm[F] != '1':
            continue
        for G in Fs:
            if clsm[G] != '5':
                continue
            bad += 1
            med = median_of(n, E, G, u, v, w)
            if med is None:
                nocyc += 1
                continue
            if med != v:
                mneq += 1
                arm = path_to(n, E, G, v, med)
            else:
                arm = path_to(n, E, G, u, med)   # R2139-A(ii): u-arm
            if arm is None:
                nocyc += 1
                continue
            rf = root[F]
            cross = [i for i in arm if rf[E[i][0]] != rf[E[i][1]]]
            A = 0
            used = 0
            for i in arm:
                if i in cross:
                    case = A | (1 << i)
                    if acyc[F | case]:
                        A = case
                        used += 1
            Fp = F | A
            Gp = G & ~A
            if not acyc[Fp] or not acyc[Gp]:
                nocyc += 1
                continue
            cf = cls_of(root[Fp], u, v, w)
            cg = cls_of(root[Gp], u, v, w)
            if (cf, cg) in POS:
                valid += 1
                mu = (F | G, F & G)
                buckets.setdefault(mu, []).append((med == v, (Fp, Gp)))
            else:
                badcell += 1
                if verbose and badcell <= 5:
                    print('   badcell', cf, cg, 'm==v', med == v, 'A-size', bin(A).count('1'))
    for mu, lst in buckets.items():
        seen = set()
        st = {True: set(), False: set()}
        for (flag, img) in lst:
            if img in seen:
                coll += 1
            seen.add(img)
            if img in st[flag]:
                pass
            st[flag].add(img)
    print(f'{name}: bad(1,5)={bad} valid={valid} badcell={badcell} no-acyc={nocyc} '
          f'm!=v={mneq} collisions={coll} buckets={len(buckets)}')


if __name__ == '__main__':
    graphs = {
        'C5': (5, [(i, (i + 1) % 5) for i in range(5)], (0, 1, 2)),
        'C6': (6, [(i, (i + 1) % 6) for i in range(6)], (0, 1, 2)),
        'C7': (7, [(i, (i + 1) % 7) for i in range(7)], (0, 1, 2)),
        'W4': (5, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)], (0, 1, 2)),
        'K33': (6, [(a, 3 + b) for a in range(3) for b in range(3)], (0, 1, 3)),
        'prism': (6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)], (0, 1, 3)),
    }
    for nm, (n, E, tr) in graphs.items():
        run(nm, n, E, *tr, verbose=True)
