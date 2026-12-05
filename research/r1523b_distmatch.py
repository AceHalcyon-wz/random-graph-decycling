# -*- coding: utf-8 -*-
"""R1523-B: 固定实例集的「距离 <= K 注入」阶梯检验（K=1..4）。
同一批实例依次测 K=1,2,3,4 的二部图（SI 侧饱和匹配）；输出每实例每 K 的饱和性与
SI 到负类的距离直方图。
"""
import importlib.util, os, random, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1523b', os.path.join(HERE, 'r1517a_median.py'))
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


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


def prep(n, E, g, a, b):
    masks = med.enumerate_colorings(n, E)
    if not masks:
        return None
    m = len(E)
    info = {}
    for x in masks:
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        info[x] = (tA, tB, med.eta(tA, tB))
    maskset = set(masks)
    nb = {x: [x ^ (1 << i) for i in range(m) if (x ^ (1 << i)) in maskset] for x in masks}
    SI = [x for x in masks if info[x][2] > 0]
    NEG = [x for x in masks if info[x][2] < 0]
    return masks, nb, SI, NEG


def dist_hist(nb, SI, NEG_idx, Kmax):
    """对每个 SI 做 BFS（<=Kmax），返回每个 SI 到负类的最短距离（或 inf）。"""
    out = []
    for s in SI:
        seen = {s}
        frontier = [s]
        found = None
        for d in range(1, Kmax + 1):
            nxt = []
            hit = False
            for u in frontier:
                for w in nb[u]:
                    if w not in seen:
                        seen.add(w)
                        nxt.append(w)
                        if w in NEG_idx:
                            hit = True
            if hit:
                found = d
                break
            frontier = nxt
        out.append(found if found is not None else 10 ** 9)
    return out


def main():
    rng = random.Random(2718281)
    insts = []
    for n in (7, 8, 9):
        for m in (2 * n - 4, 2 * n - 5, 2 * n - 6, n + 2):
            if m < n:
                continue
            for t in range(3):
                allp = [(i, j) for i in range(n) for j in range(i + 1, n)]
                rng.shuffle(allp)
                E = allp[:m]
                while len(E) < m:
                    u, v = rng.sample(range(n), 2)
                    if u > v:
                        u, v = v, u
                    E.append((u, v))
                g, a, b = rng.sample(range(n), 3)
                insts.append((n, m, E, (g, a, b)))
    agg = {}
    rows = []
    for (n, m, E, (g, a, b)) in insts:
        pr = prep(n, E, g, a, b)
        if pr is None:
            continue
        masks, nb, SI, NEG = pr
        if not SI:
            continue
        NEG_idx = {x: j for j, x in enumerate(NEG)}
        # BFS 距离直方图（到负类的最短距离，<=4）
        dh = dist_hist(nb, SI, NEG_idx, 4)
        # 每个 K 的二部图 + 匹配
        res = {}
        for K in (1, 2, 3, 4):
            adj = []
            for s in SI:
                seen = {s}
                frontier = [s]
                hit = set()
                for d in range(K):
                    nxt = []
                    for u in frontier:
                        for w in nb[u]:
                            if w not in seen:
                                seen.add(w)
                                nxt.append(w)
                                if w in NEG_idx:
                                    hit.add(NEG_idx[w])
                    frontier = nxt
                adj.append(sorted(hit))
            if K == 1 and all(not aa for aa in adj):
                pass
            match = hopcroft_karp(adj, len(SI), len(NEG))
            res[K] = (match, len(SI), len(NEG))
        row = {'n': n, 'm': m, 'nSI': len(SI), 'nNEG': len(NEG),
               'dist_hist': dict(collections.Counter(dh)), 'K': {}}
        for K, (match, si, neg) in res.items():
            row['K'][K] = {'match': match, 'sat': match == si, 'def': si - match}
        rows.append(row)
        for K in (1, 2, 3, 4):
            a2 = agg.setdefault(K, {'inst': 0, 'unsat': 0, 'SI': 0, 'matched': 0,
                                    'd1_hit': 0})
            a2['inst'] += 1
            a2['SI'] += row['nSI']
            a2['matched'] += row['K'][K]['match']
            if not row['K'][K]['sat']:
                a2['unsat'] += 1
            a2['d1_hit'] += row['dist_hist'].get(1, 0)
    print(json.dumps({str(K): v for K, v in agg.items()}, ensure_ascii=False))
    print('unsat instances (K=3):', [(r['n'], r['m'], r['nSI'], r['nNEG']) for r in rows
                                     if not r['K'][3]['sat']][:20])
    print('unsat instances (K=4):', [(r['n'], r['m'], r['nSI'], r['nNEG']) for r in rows
                                     if not r['K'][4]['sat']][:20])
    # 距离直方图汇总
    tot = collections.Counter()
    for r in rows:
        tot.update(r['dist_hist'])
    print('distance hist total:', dict(sorted(tot.items())))
    json.dump({'agg': {str(k): v for k, v in agg.items()}, 'rows': rows,
               'dhist': {str(k): v for k, v in tot.items()}},
              open(os.path.join(HERE, 'r1523b_distmatch.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1523b_distmatch.json')


if __name__ == '__main__':
    main()