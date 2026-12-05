# -*- coding: utf-8 -*-
"""R1530-A: 修复版删-缩归纳的「存在边」检验：
   (GQ)  ∃ g:  Q_{G-g}(e,f) + t * CROSS_G(e,f;g)  >= 0     （t 固定）
因为 Q_G = Q_{G-g} + t*CROSS + t^2*Q_{G/g}，若 (GQ) 且 Q_{G-g},Q_{G/g}>=0（归纳），
则 Q_G>=0。本脚本在大量小图/已知例外/3-连通族上检验 (GQ)。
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


def q_polys(eng, e, f, exclude_g=None):
    ie, jf = eng.idx[e], eng.idx[f]
    if exclude_g is None:
        B = eng.pol()
        Ae = eng.pol(include=(ie,))
        Af = eng.pol(include=(jf,))
        C = eng.pol(include=(ie, jf))
    else:
        ig = eng.idx[exclude_g]
        B = eng.pol(exclude=(ig,))
        Ae = eng.pol(include=(ie,), exclude=(ig,))
        Af = eng.pol(include=(jf,), exclude=(ig,))
        C = eng.pol(include=(ie, jf), exclude=(ig,))
    return eng_mod.psub(eng_mod.pmul(Ae, Af), eng_mod.pmul(B, C))


def test_pair(eng, e, f, ts):
    gs = [g for g in eng.E if g not in (e, f)]
    if not gs:
        return None
    QG = q_polys(eng, e, f)
    Qmin = {}
    CROSS = {}
    for g in gs:
        Qmin[g] = q_polys(eng, e, f, exclude_g=g)
        CROSS[g] = eng_mod.cross_poly(eng, e, f, g)
    out = {}
    for t in ts:
        ok = False
        for g in gs:
            lhs = eng_mod.pval(Qmin[g], t) + t * eng_mod.pval(CROSS[g], t)
            if lhs >= 0:
                ok = True
                break
        out[t] = ok
    return {'QG': QG, 'ok': out, 'n_g': len(gs)}


def rand_graph(n, m, rng):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    return [tuple(sorted(x)) for x in allp[:min(m, len(allp))]]


def main():
    rng = random.Random(112358)
    ts = [1, 2, 10, 100, 1000]
    cache = {}
    agg = {t: {'pairs': 0, 'ok': 0, 'bad': []} for t in ts}
    graphs = []
    # 已知例外与对照
    graphs.append((6, [(0, 1), (0, 3), (0, 4), (1, 4), (1, 5), (2, 3), (2, 4), (2, 5)]))
    graphs.append((6, [(0, 2), (0, 3), (1, 2), (1, 3), (1, 4), (1, 5), (2, 3), (2, 5), (3, 4), (3, 5)]))
    graphs.append((4, eng_mod.K(4)))
    graphs.append((5, eng_mod.K(5)))
    for trial in range(40):
        n = rng.choice([4, 5, 6, 7])
        m = rng.randint(n, min(2 * n, n * (n - 1) // 2))
        graphs.append((n, rand_graph(n, m, rng)))
    # 3-连通随机
    if nx is not None:
        for _ in range(6):
            n = rng.choice([7, 8])
            m = rng.randint(3 * n // 2, 2 * n)
            allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
            rng.shuffle(allp)
            E = [tuple(x) for x in allp[:m]]
            G = nx.Graph(E)
            if nx.is_connected(G) and nx.node_connectivity(G) >= 3:
                graphs.append((n, [tuple(sorted(e)) for e in E]))
    seen = set()
    for (n, E) in graphs:
        E = [tuple(sorted(e)) for e in dict.fromkeys(E)]
        key = (n, tuple(E))
        if key in seen:
            continue
        seen.add(key)
        if len(E) > 16:
            continue
        eng = eng_mod.NpEngine(n, E)
        pairs = [(E[i], E[j]) for i in range(len(E)) for j in range(i + 1, len(E))]
        rng.shuffle(pairs)
        for (e, f) in pairs[:15]:
            r = test_pair(eng, e, f, ts)
            if r is None:
                continue
            for t in ts:
                agg[t]['pairs'] += 1
                if r['ok'][t]:
                    agg[t]['ok'] += 1
                elif len(agg[t]['bad']) < 6:
                    agg[t]['bad'].append({'n': n, 'E': E, 'e': list(e), 'f': list(f)})
        print('done n=%d m=%d' % (n, len(E)))
    for t in ts:
        print('t=%d pairs=%d ok=%d bad=%d' % (t, agg[t]['pairs'], agg[t]['ok'],
                                              agg[t]['pairs'] - agg[t]['ok']))
        for b in agg[t]['bad'][:3]:
            print('  BAD', b)
    json.dump({str(t): {'pairs': agg[t]['pairs'], 'ok': agg[t]['ok'],
                        'bad': agg[t]['bad']} for t in ts},
              open(os.path.join(HERE, 'r1530a_gq.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1530a_gq.json')


if __name__ == '__main__':
    main()