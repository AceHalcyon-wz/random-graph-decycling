# -*- coding: utf-8 -*-
"""R1529-A: 3-连通图在 t=1000 的「无好边」反例定向搜索（(CL″) 的边界）。"""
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


def main():
    rng = random.Random(424242)
    ts = [10, 100, 300, 1000, 3000]
    cache = {}
    found = []
    tried = 0
    for trial in range(400):
        n = rng.choice([7, 8, 9, 10])
        m = rng.randint(3 * n // 2, 2 * n)
        if m > n * (n - 1) // 2:
            continue
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        if nx is None:
            continue
        G = nx.Graph(E)
        if not nx.is_connected(G) or nx.node_connectivity(G) < 3:
            continue
        tried += 1
        E = [tuple(sorted(e)) for e in dict.fromkeys(E)]
        if len(E) > 18:
            continue
        pairs = [(E[i], E[j]) for i in range(len(E)) for j in range(i + 1, len(E))]
        rng.shuffle(pairs)
        for (e, f) in pairs[:20]:
            r = eng_mod.good_exists(n, E, e, f, ts, cache)
            if r[ts[0]] is None:
                continue
            bad = [t for t in ts if r[t] is False]
            if bad:
                rec = {'n': n, 'm': len(E), 'E': E, 'e': e, 'f': f,
                       'bad_t': bad}
                # 重算 CROSS 多项式以便核验
                key = (n, tuple(sorted(tuple(x) for x in E)))
                if key not in cache:
                    cache[key] = eng_mod.NpEngine(n, E)
                eng = cache[key]
                gs = [g for g in eng.E if g not in (e, f)]
                polys = {str(g): eng_mod.cross_poly(eng, e, f, g) for g in gs}
                rec['polys'] = polys
                found.append(rec)
                print('FOUND n=%d m=%d e=%s f=%s bad_t=%s' % (n, len(E), e, f, bad))
                for g, P in polys.items():
                    vals = {t: eng_mod.pval(P, t) for t in ts}
                    print('   g=%s C=%s vals=%s' % (g, P, vals))
                if len(found) >= 3:
                    break
        if len(found) >= 3:
            break
    print('3-connected graphs tested:', tried, 'found', len(found))
    json.dump(found, open(os.path.join(HERE, 'r1529a_3conn_t.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1529a_3conn_t.json')


if __name__ == '__main__':
    main()