# -*- coding: utf-8 -*-
"""R1519-E: re-analysis with the CORRECT eta classes and the full negative set.

Reuses the graphs stored in research/r1519d_injection.json.

Key corrections vs r1519c/r1519d:
  * negative classes are (T1,T2) and every (P, tB) with tB != I  [eta definition]
    -- (T2,T1), (T2,P) etc. are ZERO classes.
  * a B-edge e (inside the Steiner subtree T of g,a,b) flipped B->A is a legal move
    leading to a NEGATIVE colouring iff
        e crosses the two A-components of a and b      (any branch; target (P,*))
     or e crosses the A-components of g and a and lies on the a-branch (target (T1,T2)).
    Call these GOOD edges.
Questions answered:
  Q1 does every SI colouring have a good edge?
  Q2 does a matching saturating SI exist into ALL negatives (nonPP + PP)?
     (this is exactly what #SI <= #neg_all, i.e. S <= 0, would need)
  Q3 how injective are canonical 'first good edge' rules?
"""
import json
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


def steiner_edges(n, edges, mask, g, a, b):
    """union of the three B-paths; returns dict edge->set of branch tags."""
    pe_ga = path_edges(n, edges, mask, g, a)
    pe_gb = path_edges(n, edges, mask, g, b)
    pe_ab = path_edges(n, edges, mask, a, b)
    tags = {}
    for e in pe_ga:
        tags.setdefault(e, set()).add('ga')
    for e in pe_gb:
        tags.setdefault(e, set()).add('gb')
    for e in pe_ab:
        tags.setdefault(e, set()).add('ab')
    return tags


def branch_of(e, tags, n, edges, mask, g, a, b):
    """which terminal branch (towards g/a/b) does edge e lie on?
    e lies on branch x iff it is on the path t-x, i.e. on the two paths x-other."""
    s = tags[e]
    if 'ab' in s and 'ga' in s:
        return 'a'
    if 'ab' in s and 'gb' in s:
        return 'b'
    if 'ga' in s and 'gb' in s:
        return 'g'
    return None


def analyse(graph):
    n, m, edges, g, a, b = graph['n'], graph['m'], graph['edges'], graph['g'], graph['a'], graph['b']
    full = (1 << m) - 1
    col = med.enumerate_colorings(n, edges)
    SI = []
    NEGall = []
    cls = {}
    for mask in col:
        t = med.kind(mask, n, edges, g, a, b)
        cls[mask] = t
        ev = eta(t[0], t[2])
        if ev == 1:
            SI.append(mask)
        elif ev == -1:
            NEGall.append(mask)
    out = dict(counts=dict(n=n, m=m, nSI=len(SI), nNEGall=len(NEGall)))
    if not SI:
        return out
    negset = set(NEGall)
    # good-edge sets
    good = {}
    no_good = 0
    for x in SI:
        ac = comp_of(n, edges, x)
        tags = steiner_edges(n, edges, full ^ x, g, a, b)
        gl = []
        for (e, tg) in tags.items():
            u, v = edges[e]
            lu, lv = ac[u], ac[v]
            if lu == lv:
                continue
            su = 'g' if lu == ac[g] else ('a' if lu == ac[a] else ('b' if lu == ac[b] else None))
            sv = 'g' if lv == ac[g] else ('a' if lv == ac[a] else ('b' if lv == ac[b] else None))
            if su is None or sv is None:
                continue
            pair = {su, sv}
            br = branch_of(e, tags, n, edges, full ^ x, g, a, b)
            if pair == {'a', 'b'}:
                gl.append(e)
            elif pair == {'g', 'a'} and br == 'a':
                gl.append(e)
        good[x] = gl
        if not gl:
            no_good += 1
    out['good'] = dict(no_good=no_good, total=len(SI),
                       hist={})
    hist = {}
    for x in SI:
        hist[len(good[x])] = hist.get(len(good[x]), 0) + 1
    out['good']['hist'] = hist
    # matching into ALL negatives
    idxN = {c: i for i, c in enumerate(NEGall)}
    elist = []
    for i, x in enumerate(SI):
        for e in good[x]:
            z = x ^ (1 << e)
            if z in negset:
                elist.append((i, idxN[z]))
    mm = kuhn(len(SI), len(NEGall), elist)
    out['matching_all'] = dict(size=mm, saturates_SI=(mm == len(SI)), n_edges=len(elist))
    # canonical rules: order good edges by (branch tag order, path position)
    for name, key in (('by_index', lambda e: e), ('by_index_desc', lambda e: -e)):
        img = {}
        bad = 0
        for x in SI:
            gl = sorted(good[x], key=key)
            if not gl:
                continue
            z = x ^ (1 << gl[0])
            if z not in negset:
                bad += 1
            img.setdefault(z, []).append(x)
        coll = sum(len(v) - 1 for v in img.values() if len(v) > 1)
        out['rule_' + name] = dict(bad=bad, collisions=coll,
                                   injective=(coll == 0 and out['good']['no_good'] == 0),
                                   n_img=len(img))
    return out


def main():
    d = json.load(open('research/r1519d_injection.json', encoding='utf-8'))
    rows = []
    for r in d['rows']:
        g = r['graph']
        try:
            out = analyse(g)
        except Exception as exc:  # pragma: no cover
            print('skip', exc)
            continue
        out['graph'] = g
        rows.append(out)
    agg = {}
    for r in rows:
        for k, v in r.items():
            if k in ('counts', 'graph'):
                continue
            if k == 'good':
                d2 = agg.setdefault('good', dict(no=0, tot=0))
                d2['no'] += v['no_good']
                d2['tot'] += v['total']
                continue
            if k == 'matching_all':
                d2 = agg.setdefault(k, dict(fail=0, tot=0, edges=0))
                d2['fail'] += 0 if v['saturates_SI'] else 1
                d2['edges'] += v['n_edges']
                d2['tot'] += 1
                continue
            d2 = agg.setdefault(k, dict(fail=0, tot=0, coll=0, bad=0))
            d2['fail'] += 0 if v['injective'] else 1
            d2['coll'] += v['collisions']
            d2['bad'] += v['bad']
            d2['tot'] += 1
    json.dump(dict(rows=rows, agg=agg), open('research/r1519e_good.json', 'w'),
              ensure_ascii=False, indent=1)
    for k, v in sorted(agg.items()):
        print(k, v)
    print('instances', len(rows))
    # extra: record m breakdown of matching
    bym = {}
    for r in rows:
        key = (r['counts']['n'], r['counts']['m'])
        d2 = bym.setdefault(key, dict(fail=0, tot=0))
        d2['tot'] += 1
        if not r['matching_all']['saturates_SI']:
            d2['fail'] += 1
    print('matching_all by (n,m):', dict(sorted(bym.items())))


if __name__ == '__main__':
    main()