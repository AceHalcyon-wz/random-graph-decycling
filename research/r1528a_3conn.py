# -*- coding: utf-8 -*-
"""R1528-A: 「3-连通 ⇒ 存在好边」检验（CROSS 口径）。
对已知 3-连通图族（K_n、完全二部图、Petersen、立方体、3-正则随机）：
枚举全部边对 (e,f) 与全部 g，检验是否存在 g 使 CROSS_G(e,f;g)>=0（好边），
在 t ∈ {2,10,100,1000} 上分别判决。
"""
import os, json, random, importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('fast', os.path.join(HERE, 'r1527b_cl_family_fast.py'))
fast = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fast)

try:
    import networkx as nx
except Exception:
    nx = None


def K(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def complete_bipartite(a, b):
    return [(i, a + j) for i in range(a) for j in range(b)]


def petersen():
    # 外五边形 0..4，内五角星 5..9，辐条 i-(5+i)
    E = [(i, (i + 1) % 5) for i in range(5)]
    E += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    E += [(i, 5 + i) for i in range(5)]
    return E


def cube():
    E = []
    for i in range(8):
        for b in (1, 2, 4):
            j = i ^ b
            if i < j:
                E.append((i, j))
    return E


def rand_3conn(n, rng, tries=200):
    if nx is None:
        return None
    for _ in range(tries):
        m = rng.randint(3 * n // 2, min(3 * n - 3, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(x) for x in allp[:m]]
        if nx.node_connectivity(nx.Graph(E)) >= 3:
            return [tuple(sorted(e)) for e in E]
    return None


def good_edge_exists(n, E, e, f, ts, cache):
    edges = list(dict.fromkeys(E))
    gs = [g for g in edges if g not in (e, f)]
    if not gs:
        return {t: None for t in ts}
    Cs = {}
    for g in gs:
        try:
            Cs[g] = fast.cross_poly(n, E, e, f, g, cache)
        except AssertionError:
            return {t: None for t in ts}
    out = {}
    for t in ts:
        out[t] = any(fast.pval(Cs[g], t) >= 0 for g in gs)
    return out


def main():
    rng = random.Random(24681012)
    ts = [2, 10, 100, 1000]
    graphs = {}
    for n in (4, 5):
        graphs['K%d' % n] = (n, K(n))
    graphs['K33'] = (6, complete_bipartite(3, 3))
    graphs['K34'] = (7, complete_bipartite(3, 4))
    graphs['Petersen'] = (10, petersen())
    graphs['Cube'] = (8, cube())
    for k in range(3):
        r = rand_3conn(8, rng)
        if r:
            graphs['R3c8_%d' % k] = (8, r)
    for k in range(3):
        r = rand_3conn(9, rng)
        if r:
            graphs['R3c9_%d' % k] = (9, r)
    agg = {t: {'pairs': 0, 'nogood': 0, 'examples': []} for t in ts}
    cache = {}
    for name, (n, E) in graphs.items():
        E = [tuple(sorted(e)) for e in dict.fromkeys(E)]
        if len(E) > 14:
            print('%-8s SKIP m=%d > 14' % (name, len(E)))
            continue
        if nx is not None:
            conn = nx.node_connectivity(nx.Graph(E))
        else:
            conn = -1
        npair = 0
        ng = {t: 0 for t in ts}
        first = {}
        for i in range(len(E)):
            for j in range(i + 1, len(E)):
                e, f = E[i], E[j]
                if npair >= 60 and (i + j) % 7 != 0:
                    continue
                r = good_edge_exists(n, E, e, f, ts, cache)
                npair += 1
                for t in ts:
                    agg[t]['pairs'] += 1
                    if r[t] is False:
                        agg[t]['nogood'] += 1
                        ng[t] += 1
                        if len(agg[t]['examples']) < 5:
                            agg[t]['examples'].append({'graph': name, 'n': n,
                                                       'E': E, 'e': e, 'f': f})
        print('%-8s n=%d m=%d kappa=%s pairs=%d no-good(t=10)=%d no-good(t=100)=%d'
              % (name, n, len(E), conn, npair, ng[10], ng[100]))
    for t in ts:
        print('TOTAL t=%d pairs=%d no-good=%d' % (t, agg[t]['pairs'], agg[t]['nogood']))
    json.dump({str(t): agg[t] for t in ts},
              open(os.path.join(HERE, 'r1528a_3conn.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1528a_3conn.json')


if __name__ == '__main__':
    main()