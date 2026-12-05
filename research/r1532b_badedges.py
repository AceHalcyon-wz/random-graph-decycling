# -*- coding: utf-8 -*-
"""R1532-B: R-归纳 (i) 更大样本机械验证；(ii) 坏边特征刻画。
坏边 = 非终端边 e，其 M_R = (R(H)-R(H-e)-t^2 R(H/e))/t 系数含负。
特征：是否桥、H-e 连通性、端点终端邻接数、端点间距离到终端、边数等。
"""
import importlib.util, os, json, random, sys, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rr', os.path.join(HERE, 'r1531a_Rrec.py'))
rr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rr)
spec2 = importlib.util.spec_from_file_location('vf', os.path.join(HERE, 'r1532a_verifier.py'))
vf = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(vf)
try:
    import networkx as nx
except Exception:
    nx = None
sys.setrecursionlimit(20000)
TERMS = (0, 1, 2, 3)


def graph_features(n, E, e):
    if nx is None:
        return {}
    G = nx.Graph(E)
    bridges = set(tuple(sorted(b)) for b in nx.bridges(G)) if nx.is_connected(G) else set()
    return {'is_bridge': tuple(sorted(e)) in bridges,
            'm': len(E), 'n': n}


def analyze_edges(n, E):
    nonterm = [(x, y) for (x, y) in E if x not in TERMS and y not in TERMS]
    out = []
    N, X, R = rr.N_X_R(n, E, TERMS)
    for e in nonterm:
        n1, E1, _ = rr.remove(n, E, e)
        n2, E2, t2 = rr.contract(n, E, e, TERMS)
        R1 = rr.N_X_R(n1, E1, TERMS)[2]
        R2 = rr.N_X_R(n2, E2, t2)[2]
        num = rr.psub(rr.psub(R, R1), [0, 0] + R2)
        if len(num) == 0 or num[0] != 0:
            out.append({'e': e, 'divisible': False})
            continue
        M = rr.trim(num[1:])
        negs = [i for i, c in enumerate(M) if c < 0]
        out.append({'e': e, 'divisible': True, 'nonneg': rr.nonneg(M),
                    'neg_deg': negs, 'M': M, 'deg': len(M) - 1,
                    'feat': graph_features(n, E, e)})
    return out


def main():
    rng = random.Random(13571113)
    # (i) 更大样本机械验证
    ver = vf.Verifier()
    tot = 0
    fails = []
    for trial in range(140):
        n = rng.choice([6, 7, 8, 9])
        m = rng.randint(n, min(13, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        tot += 1
        if not ver.verify(n, E, TERMS):
            fails.append({'n': n, 'E': E})
    print('PART1 graphs', tot, 'fail', len(fails), 'base_cases', ver.base_cases,
          'base_bad', len(ver.base_bad), 'memo', len(ver.memo))
    # (ii) 坏边特征
    bad_edges = []
    good = 0
    tot_edges = 0
    for trial in range(60):
        n = rng.choice([6, 7, 8])
        m = rng.randint(n, min(13, n * (n - 1) // 2))
        allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
        rng.shuffle(allp)
        E = [tuple(sorted(x)) for x in allp[:m]]
        res = analyze_edges(n, E)
        for r in res:
            if not r.get('divisible'):
                continue
            tot_edges += 1
            if r['nonneg']:
                good += 1
            else:
                bad_edges.append({'n': n, 'E': E, 'e': r['e'], 'M': r['M'],
                                  'neg_deg': r['neg_deg'], 'deg': r['deg'],
                                  'feat': r['feat']})
    print('PART2 edges', tot_edges, 'good', good, 'bad', len(bad_edges))
    for b in bad_edges[:6]:
        print('BAD', b['n'], b['e'], 'm=', len(b['E']), 'neg_deg', b['neg_deg'],
              'deg', b['deg'], 'feat', b['feat'])
        print('   M =', b['M'])
    json.dump({'part1': {'graphs': tot, 'fails': fails,
                         'base_cases': ver.base_cases, 'base_bad': ver.base_bad[:20]},
               'part2': {'edges': tot_edges, 'good': good, 'bad': bad_edges[:50]}},
              open(os.path.join(HERE, 'r1532b_badedges.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1532b_badedges.json')


if __name__ == '__main__':
    main()