# -*- coding: utf-8 -*-
"""R1519-B: canonical-rule variants for maps neg->SI and SI->neg at m=2n-4.

Rule family: given a negative colouring y (tA in {T1,T2,P}), walk the unique A-path
between the pair of terminals whose connectivity defines tA, list edges that cross
B-components, and pick a crossing edge by position (first/last/mid).  Flip it A->B.
Check image class (should be (S,I)) and injectivity across all negatives.
Symmetrically: from an SI colouring x, walk the unique B-path a->b, list edges
crossing A-components, flip B->A by position; check target is negative and injectivity.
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
    A = [[] for _ in range(n)]
    for i, (u, v) in enumerate(edges):
        if (mask >> i) & 1:
            A[u].append((v, i))
            A[v].append((u, i))
    return A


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
    A = adj(n, edges, mask)
    prev = {s: (None, None)}
    st = [s]
    while st:
        x = st.pop()
        if x == t:
            break
        for (y, i) in A[x]:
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


def cross_edges(edges, path, refcomp):
    out = []
    for i in path:
        u, v = edges[i]
        if refcomp[u] != refcomp[v]:
            out.append(i)
    return out


def pick(lst, pos):
    if not lst:
        return None
    if pos == 'first':
        return lst[0]
    if pos == 'last':
        return lst[-1]
    return lst[len(lst) // 2]


def run(n, edges, g, a, b, m):
    col = med.enumerate_colorings(n, edges)
    SI = []
    NEG = []
    for mask in col:
        tA, cA, tB, cB = med.kind(mask, n, edges, g, a, b)
        if tA == 'S' and tB == 'I':
            SI.append(mask)
        elif tA in ('T1', 'T2', 'P') and tB in ('T2', 'T1', 'P'):
            NEG.append(mask)
    res = {}
    full = (1 << m) - 1
    for pos in ('first', 'last', 'mid'):
        img = {}
        okall = True
        for y in NEG:
            tA, cA, tB, cB = med.kind(y, n, edges, g, a, b)
            bc = comp_of(n, edges, full ^ y)
            if tA == 'T1':
                p = path_edges(n, edges, y, g, a)
            elif tA == 'T2':
                p = path_edges(n, edges, y, g, b)
            else:
                p = path_edges(n, edges, y, a, b)
            ce = cross_edges(edges, p, bc)
            e = pick(ce, pos)
            if e is None:
                okall = False
                continue
            z = y ^ (1 << e)
            tA2, cA2, tB2, cB2 = med.kind(z, n, edges, g, a, b)
            if not (tA2 == 'S' and tB2 == 'I'):
                okall = False
            img.setdefault(z, []).append(y)
        coll = sum(len(v) - 1 for v in img.values() if len(v) > 1)
        res['neg2SI_' + pos] = dict(target_ok=okall, n_src=len(NEG), n_img=len(img),
                                    collisions=coll,
                                    injective=(coll == 0 and len(img) == len(NEG)),
                                    covers_SI=(set(img) == set(SI)))
        img2 = {}
        ok2 = True
        for x in SI:
            ac = comp_of(n, edges, x)
            p = path_edges(n, edges, full ^ x, a, b)
            ce = cross_edges(edges, p, ac)
            e = pick(ce, pos)
            if e is None:
                ok2 = False
                continue
            z = x ^ (1 << e)
            tA2, cA2, tB2, cB2 = med.kind(z, n, edges, g, a, b)
            if not (tA2 in ('T1', 'T2', 'P') and tB2 in ('T2', 'T1', 'P')):
                ok2 = False
            img2.setdefault(z, []).append(x)
        coll2 = sum(len(v) - 1 for v in img2.values() if len(v) > 1)
        res['SI2neg_' + pos] = dict(target_ok=ok2, n_src=len(SI), n_img=len(img2),
                                    collisions=coll2,
                                    injective=(coll2 == 0 and len(img2) == len(SI)),
                                    covers_neg=(set(img2) == set(NEG)))
    res['counts'] = dict(n=n, m=m, nSI=len(SI), nNEG=len(NEG))
    return res


def main():
    rng = random.Random(20251023)
    out = []
    for n in (8, 9, 10):
        m = 2 * n - 4
        made = 0
        tries = 0
        while made < 12 and tries < 4000:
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
            r = run(n, E, g, a, b, m)
            if r['counts']['nSI'] == 0:
                continue
            out.append(r)
            made += 1
    agg = {}
    for r in out:
        for k, v in r.items():
            if k == 'counts':
                continue
            d = agg.setdefault(k, dict(target_ok=True, inj=0, cov=0, tot=0, coll=0))
            d['target_ok'] &= v['target_ok']
            d['inj'] += 1 if v['injective'] else 0
            d['cov'] += 1 if (v.get('covers_SI') or v.get('covers_neg')) else 0
            d['tot'] += 1
            d['coll'] += v['collisions']
    json.dump(dict(instances=out, agg=agg), open('research/r1519b_rules.json', 'w'),
              ensure_ascii=False, indent=1)
    for k, v in agg.items():
        print(k, v)
    print('instances', len(out), 'sample counts', [r['counts'] for r in out[:6]])


if __name__ == '__main__':
    main()