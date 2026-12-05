# -*- coding: utf-8 -*-
"""R1519-D: correct-classification canonical injection search  SI -> negative.

eta convention (matches verified S = c_SI - c_T1T2 - c_PS - c_PT1 - c_PT2 - c_PP):
  eta = +1 iff tA=S and tB=I
  eta = -1 iff (tA=T1 and tB=T2) or (tA=P and tB!=I)
  eta =  0 otherwise
So negative classes are exactly: (T1,T2), (P,S), (P,T1), (P,T2), (P,P).

For an SI colouring (tA=S, tB=I): B Steiner subtree of g,a,b; flipping e in it
(valid iff e crosses A-components) gives tA' = merged pair type, tB' = split type.
Negative targets are exactly:
  merge (a,b)                      -> (P, *)   always negative
  merge (g,a) with tB'=T2          -> (T1,T2)  negative
(merge (g,b) gives (T2,*) which is never negative).

Rule family searched: on the B-path a->b take the first/last (a,b)-crossing edge;
if none, take the first/last (g,a)-crossing edge that lies on the a-branch.
Also global variants: any (a,b)-crossing edge of the Steiner tree (first seen by edge index).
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


def eta(tA, tB):
    if tA == 'S' and tB == 'I':
        return 1
    if (tA == 'T1' and tB == 'T2') or (tA == 'P' and tB != 'I'):
        return -1
    return 0


def kuhn(nl, nr, elist):
    adjl = [[] for _ in range(nl)]
    for (u, v) in elist:
        adjl[u].append(v)
    matchR = [-1] * nr

    def try_k(u, seen):
        for v in adjl[u]:
            if seen[v]:
                continue
            seen[v] = True
            if matchR[v] == -1 or try_k(matchR[v], seen):
                matchR[v] = u
                return True
        return False

    res = 0
    for u in range(nl):
        seen = [False] * nr
        if try_k(u, seen):
            res += 1
    return res


def lab_of(comp, terminals):
    """map component root -> terminal label set shorthand, restricted to labels g/a/b."""
    g, a, b = terminals
    return {comp[g]: 'g', comp[a]: 'a', comp[b]: 'b'}


def analyse(n, edges, g, a, b, m):
    full = (1 << m) - 1
    col = med.enumerate_colorings(n, edges)
    SI = []
    NEG = []
    cls = {}
    for mask in col:
        t = med.kind(mask, n, edges, g, a, b)
        cls[mask] = t
        e = eta(t[0], t[2])
        if e == 1:
            SI.append(mask)
        elif e == -1:
            NEG.append(mask)
    out = {'counts': dict(n=n, m=m, nSI=len(SI), nNEG=len(NEG))}
    if not SI:
        return out
    negset = set(NEG)
    # adjacency SI -> NEG by single flip, correct classes
    idxN = {c: i for i, c in enumerate(NEG)}
    elist = []
    neg_neigh = {}
    for i, x in enumerate(SI):
        nb = []
        d = full ^ x  # B edges (x = A mask)
        for j in range(m):
            if (d >> j) & 1:
                z = x ^ (1 << j)
                if z in negset:
                    nb.append(z)
                    elist.append((i, idxN[z]))
        neg_neigh[x] = nb
    mm = kuhn(len(SI), len(NEG), elist)
    out['matching'] = dict(size=mm, saturates_SI=(mm == len(SI)), n_edges=len(elist))
    # rule family: canonical choice among B-Steiner crossing edges
    acs = {}
    for x in SI:
        acs[x] = comp_of(n, edges, x)
    for (p, pos) in [(p, pos) for p in ('ab', 'ag', 'bg') for pos in ('first', 'last')]:
        x1, x2 = {'ab': (a, b), 'ag': (a, g), 'bg': (b, g)}[p]
        img = {}
        noedge = 0
        bad = 0
        for x in SI:
            ac = acs[x]
            pe = path_edges(n, edges, full ^ x, x1, x2)
            cr = [j for j in pe if ac[edges[j][0]] != ac[edges[j][1]]]
            if not cr:
                noedge += 1
                continue
            e = cr[0] if pos == 'first' else cr[-1]
            z = x ^ (1 << e)
            if z not in negset:
                bad += 1
            img.setdefault(z, []).append(x)
        coll = sum(len(v) - 1 for v in img.values() if len(v) > 1)
        out['rule_%s_%s' % (p, pos)] = dict(noedge=noedge, bad=bad, collisions=coll,
                                            injective=(noedge == 0 and coll == 0),
                                            n_img=len(img))
    # rule using only correct negative targets: first (a,b)-crossing on a-b path,
    # else first (g,a)-crossing on a-b path
    img = {}
    noedge = 0
    bad = 0
    for x in SI:
        ac = acs[x]
        pe = path_edges(n, edges, full ^ x, a, b)
        cr = [(j, ac[edges[j][0]], ac[edges[j][1]]) for j in pe]
        ab_cross = [j for (j, u, v) in cr
                    if {u, v} == {lab_of(ac, (g, a, b)).get(u, '?'), 'a'}] if False else []
        la = lab_of(ac, (g, a, b))
        ab = [j for (j, u, v) in cr if {la.get(u), la.get(v)} == {'a', 'b'}]
        ga = [j for (j, u, v) in cr if {la.get(u), la.get(v)} == {'g', 'a'}]
        e = ab[0] if ab else (ga[0] if ga else None)
        if e is None:
            noedge += 1
            continue
        z = x ^ (1 << e)
        if z not in negset:
            bad += 1
        img.setdefault(z, []).append(x)
    coll = sum(len(v) - 1 for v in img.values() if len(v) > 1)
    out['rule_correct_ab_first_ga_fallback'] = dict(noedge=noedge, bad=bad, collisions=coll,
                                                    injective=(noedge == 0 and coll == 0),
                                                    n_img=len(img))
    return out


def main():
    rng = random.Random(20251024)
    rows = []
    plan = []
    for n in (8, 9, 10):
        for m in (2 * n - 4, 2 * n - 5, 2 * n - 6):
            plan.append((n, m))
    for (n, m) in plan:
        made = 0
        tries = 0
        while made < 8 and tries < 20000:
            tries += 1
            E = []
            ok = True
            for _ in range(m):
                u = rng.randrange(n)
                v = rng.randrange(n)
                if u == v:
                    v = (v + 1 + rng.randrange(n - 1)) % n
                E.append((u, v))
            if len(set(tuple(sorted(e)) for e in E)) < m // 2:
                continue
            g, a, b = rng.sample(range(n), 3)
            try:
                r = analyse(n, E, g, a, b, m)
            except Exception as exc:  # pragma: no cover
                print('skip', n, m, exc)
                continue
            if r['counts']['nSI'] == 0:
                continue
            r['graph'] = dict(n=n, m=m, edges=E, g=g, a=a, b=b)
            rows.append(r)
            made += 1
    agg = {}
    for r in rows:
        for k, v in r.items():
            if k in ('counts', 'graph'):
                continue
            d = agg.setdefault(k, dict(fail=0, tot=0, coll=0, noedge=0, bad=0, edge=0))
            if k == 'matching':
                d['fail'] += 0 if v['saturates_SI'] else 1
                d['edge'] += v['n_edges']
            else:
                d['fail'] += 0 if v['injective'] else 1
                d['coll'] += v['collisions']
                d['noedge'] += v['noedge']
                d['bad'] += v['bad']
            d['tot'] += 1
    json.dump(dict(rows=rows, agg=agg), open('research/r1519d_injection.json', 'w'),
              ensure_ascii=False, indent=1)
    for k, v in sorted(agg.items()):
        print(k, v)
    print('total instances', len(rows))


if __name__ == '__main__':
    main()