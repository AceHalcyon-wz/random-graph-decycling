# -*- coding: utf-8 -*-
"""R1520-A: tau 不变性的正确口径判决。
r1518f 的 tau_inv 实际检验的是「分量内类型对的多重集在 (tA,tB)->(tB,tA) 下对称」，
不是「tau v 仍在同一分量」。本脚本(a)复算两者，(b)统计孤立染色，(c)报告真实律。
"""
import os, sys, json, random
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1517a_median import kind, eta, enumerate_colorings   # noqa

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'research', 'r1520a_tau.json')


def tau_mask(mask, m):
    return ((1 << m) - 1) ^ mask          # 交换 A/B


def analyze(n, E, g, a, b):
    m = len(E)
    masks = enumerate_colorings(n, E)
    info = {}
    for mk in masks:
        tA, cA, tB, cB = kind(mk, n, E, g, a, b)
        info[mk] = (tA, cA, tB, cB)
    # 单边翻转邻接
    adj = defaultdict(set)
    for mk in masks:
        for i in range(m):
            nk = mk ^ (1 << i)
            if nk in info:
                adj[mk].add(nk)
    # 连通分量
    seen, comps = set(), []
    for mk in masks:
        if mk in seen:
            continue
        st, comp = [mk], []
        seen.add(mk)
        while st:
            v = st.pop()
            comp.append(v)
            for w in adj[v]:
                if w not in seen:
                    seen.add(w)
                    st.append(w)
        comps.append(comp)
    cid = {}
    for i, c in enumerate(comps):
        for v in c:
            cid[v] = i
    res = {'n': n, 'm': m, 'ncolor': len(masks), 'ncomp': len(comps),
           'iso_colorings': sum(1 for mk in masks if not adj[mk]),
           'iso_comps': sum(1 for c in comps if len(c) == 1),
           'tau_same_comp': 0, 'tau_diff_comp': 0,
           'multiset_sym': 0, 'multiset_asym': 0,
           'multiset_sym_but_tau_diff': 0, 'tau_same_but_multiset_asym': 0,
           'same_comp_noniso': 0, 'diff_comp_noniso': 0}
    for c in comps:
        typ = Counter((info[x][0], info[x][2]) for x in c)
        tau_typ = Counter((info[x][2], info[x][0]) for x in c)
        msym = (typ == tau_typ)
        if msym:
            res['multiset_sym'] += 1
        else:
            res['multiset_asym'] += 1
        ok = all(cid.get(tau_mask(x, m)) == cid[x] for x in c)
        if ok:
            res['tau_same_comp'] += 1
        else:
            res['tau_diff_comp'] += 1
        if msym and not ok:
            res['multiset_sym_but_tau_diff'] += 1
        if ok and not msym:
            res['tau_same_but_multiset_asym'] += 1
        if len(c) > 1:
            if ok:
                res['same_comp_noniso'] += 1
            else:
                res['diff_comp_noniso'] += 1
    return res


def rand_graph(n, m, rng):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    return rng.sample(allp, m)


def main():
    rng = random.Random(20261023)
    rows = []
    fails = []
    for (n, m) in ((6, 8), (7, 10), (7, 9), (8, 12), (8, 11), (9, 14)):
        cnt = 0
        tries = 0
        while cnt < 12 and tries < 4000:
            tries += 1
            E = rand_graph(n, m, rng)
            g, a, b = rng.sample(range(n), 3)
            rs = analyze(n, E, g, a, b)
            if rs['ncolor'] == 0:
                continue
            rs['E'] = E
            rs['term'] = [g, a, b]
            rows.append(rs)
            cnt += 1
            if rs['tau_diff_comp'] or rs['multiset_asym']:
                fails.append(rs)
    agg = defaultdict(int)
    for r in rows:
        for k in ('ncomp', 'iso_colorings', 'iso_comps', 'tau_same_comp', 'tau_diff_comp',
                  'multiset_sym', 'multiset_asym', 'multiset_sym_but_tau_diff',
                  'tau_same_but_multiset_asym', 'same_comp_noniso', 'diff_comp_noniso'):
            agg[k] += r[k]
    agg['instances'] = len(rows)
    print('INSTANCES', len(rows))
    print(json.dumps(agg, ensure_ascii=False))
    if fails:
        f = fails[0]
        print('FIRST FAIL n=%d m=%d E=%s term=%s' % (f['n'], f['m'], f['E'], f['term']))
        print('  iso_colorings=%d tau_diff_comp=%d multiset_asym=%d'
              % (f['iso_colorings'], f['tau_diff_comp'], f['multiset_asym']))
    with open(OUT, 'w', encoding='utf-8') as fh:
        json.dump({'rows': rows, 'agg': agg}, fh, ensure_ascii=False, indent=1)
    print('WROTE', OUT)


if __name__ == '__main__':
    main()