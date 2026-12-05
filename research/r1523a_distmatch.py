# -*- coding: utf-8 -*-
"""R1523-A: (S,I) -> 负类的「小步长注入」可行性检验。
对每个实例：valid colorings 建单边翻转图；SI = η=+1，NEG = η=-1。
二部图边 = 翻转距离 <= K（BFS K 步），求饱和 SI 侧的最大匹配。
若所有实例饱和 => 「距离<=K 的注入」作为 (CS) 的证明靶成立（比单边注入弱、比全双射具体）。
K = 1,2,3 分别统计。
"""
import importlib.util, os, random, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('med1523a', os.path.join(HERE, 'r1517a_median.py'))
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


def analyze(n, E, g, a, b, K):
    masks = med.enumerate_colorings(n, E)
    if not masks:
        return None
    m = len(E)
    info = {}
    for x in masks:
        tA, cA, tB, cB = med.kind(x, n, E, g, a, b)
        info[x] = (tA, tB, cA, cB, med.eta(tA, tB))
    maskset = set(masks)
    nb = {x: [x ^ (1 << i) for i in range(m) if (x ^ (1 << i)) in maskset] for x in masks}
    SI = [x for x in masks if info[x][4] > 0]
    NEG = [x for x in masks if info[x][4] < 0]
    negidx = {x: j for j, x in enumerate(NEG)}
    # BFS <= K 步
    adj = []
    for s in SI:
        seen = {s}
        frontier = [s]
        hit = set()
        for _ in range(K):
            nxt = []
            for u in frontier:
                for w in nb[u]:
                    if w not in seen:
                        seen.add(w)
                        nxt.append(w)
                        if w in negidx:
                            hit.add(negidx[w])
            frontier = nxt
        adj.append(sorted(hit))
    match = hopcroft_karp(adj, len(SI), len(NEG))
    return {'n': n, 'm': m, 'nSI': len(SI), 'nNEG': len(NEG), 'match': match,
            'sat': match == len(SI), 'def': len(NEG) - match,
            'empty_nb': sum(1 for aa in adj if not aa)}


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
    rng = random.Random(31415)
    out = {}
    for K in (1, 2, 3):
        rows = []
        for n in (7, 8, 9):
            for m in (2 * n - 4, 2 * n - 5, 2 * n - 6, n + 2):
                if m < n:
                    continue
                for t in range(3):
                    E = rand_multigraph(n, m, rng)
                    g, a, b = rng.sample(range(n), 3)
                    r = analyze(n, E, g, a, b, K)
                    if r is None:
                        continue
                    rows.append(r)
        unsat = [r for r in rows if not r['sat']]
        empty = sum(r['empty_nb'] for r in rows)
        si = sum(r['nSI'] for r in rows)
        neg = sum(r['nNEG'] for r in rows)
        out[K] = {'instances': len(rows), 'SI': si, 'NEG': neg,
                  'unsat': len(unsat), 'empty_nb': empty,
                  'worst_def': max([r['def'] for r in rows], default=0),
                  'detail_unsat': unsat[:10]}
        print('K=%d instances=%d SI=%d NEG=%d unsat=%d empty_nb=%d worst_def=%d' %
              (K, len(rows), si, neg, len(unsat), empty, out[K]['worst_def']))
    json.dump(out, open(os.path.join(HERE, 'r1523a_distmatch.json'), 'w', encoding='utf-8'),
              ensure_ascii=False, indent=1)
    print('WROTE research/r1523a_distmatch.json')


if __name__ == '__main__':
    main()