# -*- coding: utf-8 -*-
"""R1519-C: search for a canonical injection SI -> negative colourings at m = 2n-4.

At m=2n-4 every valid colouring has c(A)+c(B)=4 (R1516-C).  Weight +1 classes:
(S,I) only.  Weight -1 classes: (T1,T2),(P,T1),(P,T2),(P,P)  (c_PS=0 here).
Hence (CS) on this layer is exactly  #SI <= #neg_all  ... no:  S = #SI - #neg_nonPP - #PP,
so S <= 0  <=>  #SI <= #neg_all.  An injection SI -> neg_all by a single flip suffices.

For an SI colouring: B is a spanning tree, A is a 3-forest with g,a,b in distinct
components.  Walk the B-path between two terminals, take crossing edges (whose endpoints
lie in different A-components), flip one B->A.  This family of rules is searched here.
"""
import json
import random
import sys

sys.path.insert(0, 'research')
import importlib.util
spec = importlib.util.spec_from_file_location('med', 'research/r1517a_median.py')
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def adj(n, edges, mask):
    adjl = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        if (mask >> i) & 1:
            adjl[u].append((v, i))
            adjl[v].append((u, i))
    return adjl


def comp_of(n, edges, mask):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    def union(x, y):
        x, y = find(x), find(y)
        if x != y:
            par[y] = x
    for i, (u, v) in enumerate(edges):
        if (mask >> i) & 1:
            union(u, v)
    return [find(i) for i in range(n)]


def path_edges(n, edges, mask, s, t):
    adjl = adj(n, edges, mask)
    prev = {s: (None, None)}
    st = [s]
    while st:
        x = st.pop()
        if x == t:
            break
        for (y, i) in adjl[x]:
            if y not in prev:
                prev[y] = (x, i)
                st.append(y)
    if t not in prev:
        return None
    out = []
    cur = t
    while cur != s:
        p, i = prev[cur]
        out.append(i)
        cur = p
    return out[::-1]


def crossing(edges, path, refcomp):
    out = []
    for i in path:
        u, v = edges[i]
        if refcomp[u] != refcomp[v]:
            out.append(i)
    return out


def choose(cr, pos):
    if not cr:
        return None
    if pos == 'first':
        return cr[0]
    if pos == 'last':
        return cr[-1]
    if pos == 'second':
        return cr[1] if len(cr) > 1 else cr[0]
    if pos == 'secondlast':
        return cr[-2] if len(cr) > 1 else cr[-1]
    raise ValueError(pos)


def kuhn(nl, nr, edges):
    """max bipartite matching, edges list (u,v) u in [nl], v in [nr]."""
    adjl = [[] for _ in range(nl)]
    for (u, v) in edges:
        adjl[u].append(v)
    matchR = [-1] * nr
    res = 0

    def try_k(u, seen):
        for v in adjl[u]:
            if seen[v]:
                continue
            seen[v] = True
            if matchR[v] == -1 or try_k(matchR[v], seen):
                matchR[v] = u
                return True
        return False

    for u in range(nl):
        seen = [False] * nr
        if try_k(u, seen):
            res += 1
    return res


RULES = [(p, pos) for p in ('ab', 'ag', 'bg') for pos in ('first', 'last', 'second', 'secondlast')]


def analyse(n, edges, g, a, b, m):
    full = (1 << m) - 1
    col = med.enumerate_colorings(n, edges)
    SI = []
    NEG = []
    for mask in col:
        tA, cA, tB, cB = med.kind(mask, n, edges, g, a, b)
        if tA == 'S' and tB == 'I':
            SI.append(mask)
        elif tA in ('T1', 'T2', 'P') and tB != 'I':
            NEG.append(mask)
    negset = set(NEG)
    out = {'counts': dict(n=n, m=m, nSI=len(SI), nNEG=len(NEG))}
    if not SI:
        return out
    # matching feasibility (single-flip adjacency)
    idxN = {c: i for i, c in enumerate(NEG)}
    adjedges = []
    for i, x in enumerate(SI):
        for j, y in enumerate(NEG):
            d = x ^ y
            if d and (d & (d - 1)) == 0:
                adjedges.append((i, j))
    mm = kuhn(len(SI), len(NEG), adjedges)
    out['matching'] = dict(size=mm, saturates_SI=(mm == len(SI)))
    # rule family
    for (p, pos) in RULES:
        x1, x2 = {'ab': (a, b), 'ag': (a, g), 'bg': (b, g)}[p]
        img = {}
        tgt_ok = True
        empty = 0
        for x in SI:
            ac = comp_of(n, edges, x)
            pe = path_edges(n, edges, full ^ x, x1, x2)
            cr = crossing(edges, pe, ac)
            e = choose(cr, pos)
            if e is None:
                empty += 1
                tgt_ok = False
                continue
            z = x ^ (1 << e)
            tA2, cA2, tB2, cB2 = med.kind(z, n, edges, g, a, b)
            if z not in negset:
                tgt_ok = False
            img.setdefault(z, []).append(x)
        coll = sum(len(v) - 1 for v in img.values() if len(v) > 1)
        out['rule_%s_%s' % (p, pos)] = dict(target_ok=tgt_ok, empty=empty, collisions=coll,
                                            injective=(empty == 0 and coll == 0),
                                            n_img=len(img))
    return out


def main():
    rng = random.Random(777001)
    rows = []
    for n in (8, 9, 10, 11):
        m = 2 * n - 4
        made = 0
        tries = 0
        while made < 15 and tries < 20000:
            tries += 1
            E = []
            for _ in range(m):
                u = rng.randrange(n)
                v = rng.randrange(n)
                if u == v:
                    v = (v + 1 + rng.randrange(n - 1)) % n
                E.append((u, v))
            if len(set(tuple(sorted(e)) for e in E)) < m // 2:
                continue
            g, a, b = rng.sample(range(n), 3)
            r = analyse(n, E, g, a, b, m)
            if r['counts']['nSI'] == 0:
                continue
            r['graph'] = dict(n=n, edges=E, g=g, a=a, b=b)
            rows.append(r)
            made += 1
    agg = {}
    for r in rows:
        for k, v in r.items():
            if k in ('counts', 'graph'):
                continue
            d = agg.setdefault(k, dict(fail=0, tot=0, coll=0))
            if k == 'matching':
                d['fail'] += 0 if v['saturates_SI'] else 1
            else:
                d['fail'] += 0 if v['injective'] else 1
                d['coll'] += v['collisions']
            d['tot'] += 1
    json.dump(dict(rows=rows, agg=agg), open('research/r1519c_injection.json', 'w'),
              ensure_ascii=False, indent=1)
    for k, v in sorted(agg.items()):
        print(k, v)
    print('total instances', len(rows))


if __name__ == '__main__':
    main()