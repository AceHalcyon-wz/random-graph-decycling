#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
research/r2465/theta_family.py

(1) R2449-A(i) 森林闭式的修正（cl=e 分支漏挂枝因子）复核。
(2) theta 族的骨架分类与 phi-坐标正系数表；给出 theta 族闭式并验证。
(3) 骨架表证书：固定骨架的有限表 => 该骨架上任意段长的无限族 tau>=0。
"""
import sys, itertools, json, os, time, random
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from series_expansion import (PHI, tau, splits_of, series_reduce, expansion,
                              cycle, theta, _uf_comp, _cls_from_comp)


# ---------- (1) 森林闭式修正 ----------
def forest_corrected(nv, edges, terms):
    """返回 (cl, pred_corrected, pred_old, tau_true)"""
    import networkx as nx
    comp = _uf_comp(nv, edges)
    cl = _cls_from_comp(comp, *terms)
    N = len(edges)
    u, v, w = terms
    G = nx.Graph()
    G.add_nodes_from(range(nv))
    G.add_edges_from(edges)
    if cl in ('n', 'a', 'b'):
        return cl, 0, 0
    if cl == 'c':
        L = nx.shortest_path_length(G, u, w)
        p = 2 * (2 ** N - 2 ** (N - L))
        return cl, p, p
    # cl = e：Steiner 树与中位点
    du = nx.single_source_shortest_path_length(G, u)
    dv = nx.single_source_shortest_path_length(G, v)
    dw = nx.single_source_shortest_path_length(G, w)
    med = None
    for x in range(nv):
        if (du[x] + dv[x] == nx.shortest_path_length(G, u, v)
                and dv[x] + dw[x] == nx.shortest_path_length(G, v, w)
                and du[x] + dw[x] == nx.shortest_path_length(G, u, w)):
            med = x
            break
    p_len, q_len, r_len = du[med], dv[med], dw[med]
    old = 0 if q_len == 0 else 2 ** (q_len + 1) - 4
    if q_len == 0:
        return cl, 0, old
    new = (2 ** (N - p_len - q_len - r_len)) * (2 ** (q_len + 1) - 4)
    return cl, new, old


def check_forest_corrected():
    rng = random.Random(2465)
    tot = 0
    bad_new = 0
    bad_old = 0
    for trial in range(800):
        nv = rng.randint(4, 9)
        edges = []
        for x in range(1, nv):
            edges.append((rng.randint(0, x - 1), x))
        terms = tuple(rng.sample(range(nv), 3))
        t, _, _ = tau(nv, edges, terms, 'A')
        t2, _, _ = tau(nv, edges, terms, 'B')
        if t != t2:
            continue
        cl, new, old = forest_corrected(nv, edges, terms)
        tot += 1
        if new != t:
            bad_new += 1
            if bad_new <= 5:
                print('  FOREST-NEW MISMATCH', nv, edges, terms, 'new', new, 'tau', t, 'cl', cl)
        if old != t:
            bad_old += 1
    return tot, bad_new, bad_old


# ---------- (2) theta 骨架分类 ----------
def canon_skeleton(snv, sedges, sterms):
    """规范形：把终端固定为 0,1,2，其余顶点按度数与邻接规范排序"""
    # 简单规范：返回 (nv, sorted edges as tuples, terms)
    return (snv, tuple(sorted(tuple(sorted(e)) for e in sedges)), tuple(sterms))


def skeleton_table(snv, sedges, sterms):
    k = len(sedges)
    tab = {}
    for r in range(k + 1):
        for S in itertools.combinations(range(k), r):
            Sset = set(S)
            sub = [sedges[i] for i in range(k) if i not in Sset]
            tt, _, _ = tau(snv, sub, sterms, 'A')
            tab[S] = tt
    return tab


def theta_skeleton_classes():
    nv, edges, pos = theta(4, 4, 4)
    classes = {}
    for terms in itertools.permutations(range(nv), 3):
        snv, sedges, slen, sterms, _ = series_reduce(nv, edges, terms)
        key = canon_skeleton(snv, sedges, sterms)
        if key not in classes:
            classes[key] = {'len': slen, 'count': 0, 'example': terms}
        classes[key]['count'] += 1
    return classes


def main():
    t0 = time.time()
    print('=== (1) R2449-A(i) 森林 cl=e 分支修正 ===', flush=True)
    tot, bn, bo = check_forest_corrected()
    print('  实例 %d；旧式 2^{q+1}-4 失配 %d；修正式 2^{N-p-q-r}(2^{q+1}-4) 失配 %d'
          % (tot, bo, bn), flush=True)

    print('=== (2) theta(4,4,4) 的骨架分类 ===', flush=True)
    classes = theta_skeleton_classes()
    print('  不同骨架类数 %d' % len(classes), flush=True)
    nallpos = 0
    for key, info in sorted(classes.items(), key=lambda kv: -kv[1]['count']):
        snv, sedges, sterms = key
        tab = skeleton_table(snv, list(sedges), sterms)
        neg = {S: c for S, c in tab.items() if c < 0}
        npos = sum(1 for c in tab.values() if c > 0)
        if not neg:
            nallpos += 1
        print('  骨架 nv=%d 边=%s 终端=%s 出现 %d 次 段长例=%s 表项 %d 非零 %d 负 %d'
              % (snv, list(sedges), sterms, info['count'], info['len'], len(tab), npos, len(neg)),
              flush=True)
        if neg:
            print('     负系数:', dict(list(neg.items())[:5]), flush=True)
    print('  全部系数非负的骨架类 %d / %d' % (nallpos, len(classes)), flush=True)

    print('=== (3) K_{2,3} 骨架（每路一个终端）的显式系数表 ===', flush=True)
    # K_{2,3}: 部 {s,t}={0,1}, {u,v,w}={2,3,4}；边 st 方向 6 条
    sedges = [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]
    sterms = (2, 3, 4)
    tab = skeleton_table(5, sedges, sterms)
    nz = {S: c for S, c in tab.items() if c != 0}
    print('  K_{2,3} 系数表非零项 %d 个：' % len(nz), flush=True)
    for S in sorted(nz, key=lambda s: (len(s), s)):
        print('    S=%s 系数=%d' % (S, nz[S]), flush=True)
    print('  负系数数:', sum(1 for c in tab.values() if c < 0), flush=True)

    print('=== (4) theta 族闭式验证（骨架表 + 段长） ===', flush=True)
    rng = random.Random(4242)
    ntest = 0
    nfail = 0
    for trial in range(400):
        l1, l2, l3 = rng.randint(1, 7), rng.randint(1, 7), rng.randint(1, 7)
        nv, edges, pos = theta(l1, l2, l3)
        if len(edges) > 14:
            continue
        cands = [x for x in range(nv)]
        if len(cands) < 3:
            continue
        terms = tuple(rng.sample(cands, 3))
        t_true, _, _ = tau(nv, edges, terms, 'A')
        snv, sedges, slen, sterms, _ = series_reduce(nv, edges, terms)
        tab = skeleton_table(snv, sedges, sterms)
        val = 0
        for S, c in tab.items():
            if c == 0:
                continue
            p = 1
            for i in S:
                p *= (2 ** slen[i] - 2)
            val += c * p
        ntest += 1
        if val != t_true:
            nfail += 1
            if nfail <= 5:
                print('  THETA FAIL', (l1, l2, l3), terms, 'true', t_true, 'formula', val,
                      'skeleton', (snv, sedges, sterms), 'len', slen, flush=True)
        if any(c < 0 for c in tab.values()):
            print('  NEG COEFF', (l1, l2, l3), terms, flush=True)
    print('  theta 实例 %d  闭式失配 %d' % (ntest, nfail), flush=True)

    print('=== (5) 骨架表证书 => 无限族（随机段长） ===', flush=True)
    rng2 = random.Random(777)
    nsk = 0
    nok = 0
    nfam = 0
    nfamfail = 0
    for trial in range(60):
        snv = rng2.randint(3, 6)
        allp = list(itertools.combinations(range(snv), 2))
        k = rng2.randint(1, min(2 * snv - 2, 2 * len(allp)))
        sedges = [allp[rng2.randrange(len(allp))] for _ in range(k)]
        sterms = tuple(rng2.sample(range(snv), 3))
        tab = skeleton_table(snv, sedges, sterms)
        nsk += 1
        if any(c < 0 for c in tab.values()):
            continue
        nok += 1
        # 用该骨架随机段长构造 alpha 并验证 tau>=0 且等于多项式值
        for rep in range(20):
            slen = [rng2.randint(1, 6) for _ in range(k)]
            # 由骨架与段长还原 alpha
            nv2 = snv
            edges2 = []
            for i, (a, b) in enumerate(sedges):
                L = slen[i]
                if L == 1:
                    edges2.append((a, b))
                else:
                    chain = [a]
                    for _ in range(L - 1):
                        chain.append(nv2)
                        nv2 += 1
                    chain.append(b)
                    for j in range(L):
                        edges2.append((chain[j], chain[j + 1]))
            t_true, _, _ = tau(nv2, edges2, sterms, 'A')
            val = 0
            for S, c in tab.items():
                if c == 0:
                    continue
                p = 1
                for i in S:
                    p *= (2 ** slen[i] - 2)
                val += c * p
            nfam += 1
            if val != t_true or t_true < 0:
                nfamfail += 1
                if nfamfail <= 5:
                    print('  FAM FAIL', (snv, sedges, sterms), slen, t_true, val, flush=True)
    print('  骨架 %d；表全非负 %d；族内实例 %d；失败 %d' % (nsk, nok, nfam, nfamfail), flush=True)
    print('=== DONE %.1fs ===' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
