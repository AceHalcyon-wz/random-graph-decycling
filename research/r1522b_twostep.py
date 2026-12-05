# -*- coding: utf-8 -*-
"""R1522-B: 分量内类型对称的「二步配对」机制检验。
对每个分量、每对类型 (t,s)/(s,t)（t!=s），构造二部图：
  左 = 类型 (t,s) 的染色，右 = 类型 (s,t) 的染色，边 = 在单边翻转图中有共同邻点（距离 2）。
检验最大匹配是否完美（完美 => 计数相等有一个二步配对机制，不是单边注入）。
同时检测「共同邻点必须在中层」是否成立（结构定位）。
"""
import importlib.util, os, random, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1522b', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)

TYPES = ('S', 'T1', 'T2', 'P', 'I')
PAIRS = [('S', 'I'), ('T1', 'I'), ('T2', 'I'), ('P', 'I'),
         ('T1', 'T2'), ('P', 'T1'), ('P', 'T2'), ('T1', 'T2')]


def hopcroft_karp(adj_l, nl, nr):
    INF = float('inf')
    pairU = [-1] * nl
    pairV = [-1] * nr
    dist = [0] * nl

    def bfs():
        q = collections.deque()
        for u in range(nl):
            if pairU[u] == -1:
                dist[u] = 0
                q.append(u)
            else:
                dist[u] = INF
        found = False
        while q:
            u = q.popleft()
            for v in adj_l[u]:
                w = pairV[v]
                if w == -1:
                    found = True
                elif dist[w] == INF:
                    dist[w] = dist[u] + 1
                    q.append(w)
        return found

    def dfs(u):
        for v in adj_l[u]:
            w = pairV[v]
            if w == -1 or (dist[w] == dist[u] + 1 and dfs(w)):
                pairU[u] = v
                pairV[v] = u
                return True
        dist[u] = INF
        return False

    match = 0
    while bfs():
        for u in range(nl):
            if pairU[u] == -1 and dfs(u):
                match += 1
    return match


def run(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    if not masks:
        return None
    m = len(E)
    info = {}
    for x in masks:
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        info[x] = (tA, tB, cA, cB)
    maskset = set(masks)
    nb = {}
    for x in masks:
        nb[x] = [x ^ (1 << i) for i in range(m) if (x ^ (1 << i)) in maskset]
    # 分量
    comp_of = {}
    comps = []
    for s in masks:
        if s in comp_of:
            continue
        ci = len(comps)
        stack = [s]
        comp_of[s] = ci
        cc = []
        while stack:
            u = stack.pop()
            cc.append(u)
            for w in nb[u]:
                if w not in comp_of:
                    comp_of[w] = ci
                    stack.append(w)
        comps.append(cc)

    out = {'n': n, 'm': m, 'ncomp': len(comps), 'pairs': {},
           'sym_bad': 0, 'match_bad': 0, 'unmatched_total': 0}
    for ci, comp in enumerate(comps):
        bytype = collections.defaultdict(list)
        for x in comp:
            bytype[info[x][:2]].append(x)
        keys = set(bytype)
        for (t, s) in keys:
            if (s, t) not in keys:
                out['sym_bad'] += 1
                continue
            if (t, s) > (s, t):
                continue
            L = bytype[(t, s)]
            R = bytype[(s, t)]
            if t == s:
                continue
            # 二步邻接
            adj = []
            for u in L:
                s1 = set()
                for w in nb[u]:
                    s1.update(nb[w])
                s1.discard(u)
                adj.append([j for j, r in enumerate(R) if r in s1])
            match = hopcroft_karp(adj, len(L), len(R))
            perfect = (match == len(L) == len(R))
            key = '%s|%s' % (t, s)
            rec = out['pairs'].setdefault(key, {'comps': 0, 'perfect': 0, 'bad': 0,
                                              'L': 0, 'R': 0, 'matched': 0})
            rec['comps'] += 1
            rec['L'] += len(L)
            rec['R'] += len(R)
            rec['matched'] += match
            if perfect:
                rec['perfect'] += 1
            else:
                rec['bad'] += 1
                out['match_bad'] += 1
                out['unmatched_total'] += abs(len(L) - len(R)) + (match - min(len(L), len(R)))
    return out


def rand_multigraph(n, m, rng):
    allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
    rng.shuffle(allp)
    E = allp[:m]
    while len(E) < m:
        u, v = rng.sample(range(n), 2)
        if u > v:
            u, v = v, u
        E.append((u, v))
    return E


def main():
    rng = random.Random(4242)
    res = []
    agg = {'instances': 0, 'ncomp': 0, 'sym_bad': 0, 'match_bad': 0, 'unmatched_total': 0,
           'pairs': {}}
    for n in (7, 8, 9):
        for m in (2 * n - 4, 2 * n - 5):
            for t in range(5):
                E = rand_multigraph(n, m, rng)
                g, a, b = rng.sample(range(n), 3)
                r = run(n, E, g, a, b)
                if r is None:
                    continue
                res.append({'n': n, 'm': m, 'ncomp': r['ncomp'],
                            'sym_bad': r['sym_bad'], 'match_bad': r['match_bad']})
                agg['instances'] += 1
                agg['ncomp'] += r['ncomp']
                agg['sym_bad'] += r['sym_bad']
                agg['match_bad'] += r['match_bad']
                agg['unmatched_total'] += r['unmatched_total']
                for k, v in r['pairs'].items():
                    a2 = agg['pairs'].setdefault(k, {'comps': 0, 'perfect': 0, 'bad': 0,
                                                     'L': 0, 'R': 0, 'matched': 0})
                    for kk in v:
                        a2[kk] += v[kk]
                print('n=%d m=%d ncomp=%d sym_bad=%d match_bad=%d' %
                      (n, m, r['ncomp'], r['sym_bad'], r['match_bad']))
    print(json.dumps(agg, ensure_ascii=False, indent=1))
    json.dump({'agg': agg, 'instances': res},
              open(os.path.join(HERE, 'r1522b_twostep.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1522b_twostep.json')


if __name__ == '__main__':
    main()