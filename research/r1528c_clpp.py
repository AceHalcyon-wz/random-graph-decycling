# -*- coding: utf-8 -*-
"""R1528-C: 修正版分类猜想 (CL″) 检验：
  异常对（全 g 的 CROSS<0） ⟹ (G,e,f) 是 K4 对边型 或 κ(G) ≤ 2。
等价：3-连通、非 K4 对边的任意边对都有好边。
本脚本：随机 3-连通稀疏图（n=7..10，m 从 1.5n 到 2n-1）+ 随机 2-连通图，
        全部/采样边对，t∈{2,7,10,100,1000} 判决。
"""
import os, json, random, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('eng', os.path.join(HERE, 'r1528b_conn.py'))
eng_mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(eng_mod)
try:
    import networkx as nx
except Exception:
    nx = None


def rand_graph_with_conn(n, m, rng, minconn, tries=600):
    if nx is None:
        return None, None
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for _ in range(tries):
        rng.shuffle(allp)
        E = [tuple(x) for x in allp[:m]]
        G = nx.Graph(E)
        if not nx.is_connected(G):
            continue
        k = nx.node_connectivity(G)
        if k >= minconn:
            return [tuple(sorted(e)) for e in E], k
    return None, None


def main():
    rng = random.Random(777333)
    ts = [2, 7, 10, 100, 1000]
    graphs = []
    for n in (7, 8, 9, 10):
        for m in (3 * n // 2, 3 * n // 2 + 1, 2 * n - 3, 2 * n - 1):
            if m > n * (n - 1) // 2 or m < n:
                continue
            E, k = rand_graph_with_conn(n, m, rng, 3)
            if E is not None:
                graphs.append(('R3_%d_%d' % (n, m), n, E, k))
    # 已知族
    graphs += [('K5', 5, eng_mod.K(5), 4), ('K33', 6, eng_mod.complete_bipartite(3, 3), 3),
               ('K34', 7, eng_mod.complete_bipartite(3, 4), 3),
               ('Petersen', 10, eng_mod.petersen(), 3),
               ('Prism5', 10, eng_mod.prism(5), 3)]
    # 2-连通对照
    for n, m in ((7, 9), (8, 11), (9, 12), (10, 14)):
        E, k = rand_graph_with_conn(n, m, rng, 2)
        if E is not None and k == 2:
            graphs.append(('R2_%d_%d' % (n, m), n, E, k))
    cache = {}
    rows = []
    agg = {str(t): {'kappa3_pairs': 0, 'kappa3_nogood': 0, 'kappa2_pairs': 0,
                    'kappa2_nogood': 0} for t in ts}
    for name, n, E, kappa in graphs:
        E = [tuple(sorted(e)) for e in dict.fromkeys(E)]
        if len(E) > 18:
            print('%-10s SKIP m=%d' % (name, len(E)))
            continue
        pairs = [(E[i], E[j]) for i in range(len(E)) for j in range(i + 1, len(E))]
        if len(pairs) > 36:
            rng.shuffle(pairs)
            pairs = pairs[:36]
        ng = {t: 0 for t in ts}
        tested = 0
        for (e, f) in pairs:
            r = eng_mod.good_exists(n, E, e, f, ts, cache)
            if r[ts[0]] is None:
                continue
            tested += 1
            for t in ts:
                if r[t] is False:
                    ng[t] += 1
        rows.append({'name': name, 'n': n, 'm': len(E), 'kappa': kappa,
                     'pairs': tested, 'nogood': {str(t): ng[t] for t in ts}})
        for t in ts:
            key = 'kappa3' if kappa >= 3 else 'kappa2'
            agg[str(t)][key + '_pairs'] += tested
            agg[str(t)][key + '_nogood'] += ng[t]
        print('%-10s n=%2d m=%2d kappa=%d pairs=%d nogood=%s'
              % (name, n, len(E), kappa, tested, {str(t): ng[t] for t in ts}))
    print('AGG', json.dumps(agg))
    json.dump({'rows': rows, 'agg': agg},
              open(os.path.join(HERE, 'r1528c_clpp.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1528c_clpp.json')


if __name__ == '__main__':
    main()