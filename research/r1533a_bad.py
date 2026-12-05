# -*- coding: utf-8 -*-
"""R1533-A: 坏边与停滞图的结构统计。
- 坏边 = 非终端边 e，M_R(H,e) 系数含负。
- 停滞图 = 有非终端边且全部为坏。
采集：随机图（n=5..9，m 受控）+ 无终端边上端点结构的图；
输出：坏边率（按边特征分层）、停滞图清单与结构。
"""
import importlib.util, os, json, random, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)
TERMS = (0, 1, 2, 3)


def edge_features(n, E, e):
    deg = collections.Counter()
    for (x, y) in E:
        deg[x] += 1
        deg[y] += 1
    u, v = e

    def tdeg(w):
        return sum(1 for (x, y) in E if (x == w and y in TERMS) or (y == w and x in TERMS))
    return {'deg_u': deg[u], 'deg_v': deg[v],
            'tdeg_u': tdeg(u), 'tdeg_v': tdeg(v),
            'uv_adj_twice': sum(1 for f in E if tuple(sorted(f)) == tuple(sorted(e))) > 1,
            'nonterm_vertices': sum(1 for w in range(n) if w not in TERMS and deg.get(w, 0) > 0)}


def edge_bad(n, E, e, cache):
    """返回 (div, nonneg, M)。"""
    key = (n, tuple(sorted(tuple(sorted(f)) for f in E)))
    if key not in cache:
        cache[key] = rr.N_X_R(n, E, TERMS)[2]
    R = cache[key]
    n1, E1, _ = rr.remove(n, E, e)
    k1 = (n1, tuple(sorted(tuple(sorted(f)) for f in E1)))
    if k1 not in cache:
        cache[k1] = rr.N_X_R(n1, E1, TERMS)[2]
    R1 = cache[k1]
    n2, E2, t2 = rr.contract(n, E, e, TERMS)
    k2 = (n2, tuple(sorted(tuple(sorted(f)) for f in E2)), tuple(t2))
    if k2 not in cache:
        cache[k2] = rr.N_X_R(n2, E2, t2)[2]
    R2 = cache[k2]
    num = rr.psub(rr.psub(R, R1), [0, 0] + R2)
    if len(num) == 0 or num[0] != 0:
        return (False, None, None)
    M = rr.trim(num[1:])
    return (True, rr.nonneg(M), M)


def main():
    rng = random.Random(2718281)
    cache = {}
    stats = collections.Counter()
    bad_edges = []
    stall = []
    total_edges = 0
    for trial in range(260):
        n = rng.choice([5, 6, 7, 8, 9])
        m = rng.randint(n, min(13, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        nonterm = [(x, y) for (x, y) in E if x not in TERMS and y not in TERMS]
        if not nonterm:
            continue
        nb = 0
        for e in nonterm:
            div, nonneg, M = edge_bad(n, E, e, cache)
            if not div:
                stats['nondiv'] += 1
                continue
            total_edges += 1
            feats = edge_features(n, E, e)
            if nonneg:
                stats['good'] += 1
            else:
                nb += 1
                stats['bad'] += 1
                if len(bad_edges) < 30:
                    bad_edges.append({'n': n, 'm': len(E), 'e': e, 'M': M,
                                      'feats': feats})
        if nb == len(nonterm):
            stall.append({'n': n, 'm': len(E), 'E': E, 'nonterm': nonterm,
                          'n_nonterm_edges': len(nonterm)})
    print('edges total', total_edges, 'good', stats['good'], 'bad', stats['bad'],
          'nondiv', stats['nondiv'])
    print('stall graphs:', len(stall))
    for s in stall[:10]:
        print('STALL n=%d m=%d nonterm=%s' % (s['n'], s['m'], s['nonterm']))
    # 坏边特征对比
    if bad_edges:
        print('bad edge sample features:')
        for b in bad_edges[:8]:
            print('  n=%d m=%d e=%s deg=%s,%s tdeg=%s,%s M=%s'
                  % (b['n'], b['m'], b['e'], b['feats']['deg_u'], b['feats']['deg_v'],
                     b['feats']['tdeg_u'], b['feats']['tdeg_v'], b['M']))
    json.dump({'stats': dict(stats), 'bad_edges': bad_edges, 'stall': stall},
              open(os.path.join(HERE, 'r1533a_bad.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1533a_bad.json')


if __name__ == '__main__':
    main()