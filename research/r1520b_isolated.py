# -*- coding: utf-8 -*-
"""R1520-B/C: 孤立染色结构定理（验证）+ (S,I) 到负类的翻转距离分布。
定理(纸面已证)：染色 (A,B) 无任何合法单边翻转 <=> 存在顶点分块 V=V1⊔..⊔Vk，
使得 A|Vi 与 B|Vi 都是 G[Vi] 的生成树（故 A,B 无跨块边），此时 tA=tB。
推论：孤立染色的 η=0，除非类型 (P,P)（η=-1）；(S,I) 永不孤立。
"""
import os, sys, json, random
from collections import Counter, defaultdict, deque

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1517a_median import kind, eta, enumerate_colorings   # noqa

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'research', 'r1520bc.json')


def comps_of(n, E, mask):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    for i, (u, v) in enumerate(E):
        if (mask >> i) & 1:
            ru, rv = f(u), f(v)
            if ru != rv:
                par[ru] = rv
    d = defaultdict(list)
    for v in range(n):
        d[f(v)].append(v)
    return list(d.values())


def is_tree_on(n, E, mask, verts):
    """mask 限制在 verts 上是否为生成树（连通且 |边|=|V|-1）"""
    vs = set(verts)
    inner = [(u, v) for i, (u, v) in enumerate(E) if (mask >> i) & 1 and u in vs and v in vs]
    if len(inner) != len(vs) - 1:
        return False
    par = {x: x for x in vs}

    def f(x):
        while par[x] != x:
            x = par[x]
        return x
    for u, v in inner:
        ru, rv = f(u), f(v)
        if ru == rv:
            return False
        par[ru] = rv
    return len({f(x) for x in vs}) == 1


def analyze(n, E, g, a, b):
    m = len(E)
    masks = enumerate_colorings(n, E)
    info = {mk: kind(mk, n, E, g, a, b) for mk in masks}
    adj = defaultdict(set)
    for mk in masks:
        for i in range(m):
            nk = mk ^ (1 << i)
            if nk in info:
                adj[mk].add(nk)
    res = {'n': n, 'm': m, 'E': E, 'term': [g, a, b], 'ncolor': len(masks),
           'iso': 0, 'iso_asym': 0, 'iso_types': Counter(), 'iso_block_theorem_ok': 0,
           'iso_eta_nonzero': 0, 'SI_iso': 0}
    # --- 孤立染色：验证分块刻画与 tA=tB
    for mk in masks:
        if adj[mk]:
            continue
        res['iso'] += 1
        tA, cA, tB, cB = info[mk]
        res['iso_types']['%s|%s' % (tA, tB)] += 1
        if tA != tB:
            res['iso_asym'] += 1
        if eta(tA, tB) != 0:
            res['iso_eta_nonzero'] += 1
        ca = comps_of(n, E, mk)
        cb = comps_of(n, E, ((1 << m) - 1) ^ mk)
        pa = sorted(tuple(sorted(c)) for c in ca)
        pb = sorted(tuple(sorted(c)) for c in cb)
        ok = (pa == pb) and all(is_tree_on(n, E, mk, c) for c in ca) \
            and all(is_tree_on(n, E, ((1 << m) - 1) ^ mk, c) for c in cb)
        if ok:
            res['iso_block_theorem_ok'] += 1
    si = [mk for mk in masks if info[mk][0] == 'S' and info[mk][2] == 'I']
    neg = [mk for mk in masks if eta(info[mk][0], info[mk][2]) < 0]
    res['nSI'] = len(si)
    res['nneg'] = len(neg)
    res['SI_iso'] += sum(1 for mk in si if not adj[mk])
    # --- BFS 距离：SI -> 负类
    dist_neg = {v: 0 for v in neg}
    dq = deque(neg)
    while dq:
        v = dq.popleft()
        for w in adj[v]:
            if w not in dist_neg:
                dist_neg[w] = dist_neg[v] + 1
                dq.append(w)
    dh = Counter()
    for mk in si:
        d = dist_neg.get(mk)
        dh[d if d is not None else -1] += 1
    res['SI_dist_to_neg'] = {str(k): v for k, v in sorted(dh.items(), key=lambda x: (x[0] is None, x[0]))}
    return res


def rand_graph(n, m, rng):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    return rng.sample(allp, m)


def main():
    rng = random.Random(31337)
    rows = []
    for (n, m) in ((8, 12), (9, 14), (10, 16), (9, 13)):
        got, tries = 0, 0
        while got < 10 and tries < 3000:
            tries += 1
            E = rand_graph(n, m, rng)
            g, a, b = rng.sample(range(n), 3)
            r = analyze(n, E, g, a, b)
            if r['ncolor'] == 0:
                continue
            got += 1
            rows.append(r)
    agg = Counter()
    dist = Counter()
    iso_types = Counter()
    for r in rows:
        for k in ('iso', 'iso_asym', 'iso_block_theorem_ok', 'iso_eta_nonzero',
                  'SI_iso', 'nSI', 'nneg'):
            agg[k] += r[k]
        iso_types.update(r['iso_types'])
        for k, v in r['SI_dist_to_neg'].items():
            dist[k] += v
    print('instances', len(rows))
    print('agg', dict(agg))
    print('iso_types', dict(iso_types))
    print('SI dist to neg', dict(sorted(dist.items())))
    # 逐实例最大距离
    worst = sorted([(max([int(k) for k in r['SI_dist_to_neg'] if k != 'None'] or [-9]), r['n'], r['m'])
                    for r in rows])
    print('worst maxdist per instance', worst[-5:])
    with open(OUT, 'w', encoding='utf-8') as fh:
        json.dump({'rows': [{k: (dict(v) if isinstance(v, Counter) else v) for k, v in r.items()}
                            for r in rows], 'agg': dict(agg)}, fh, ensure_ascii=False)
    print('WROTE', OUT)


if __name__ == '__main__':
    main()