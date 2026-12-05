# -*- coding: utf-8 -*-
"""R1704-B: d=5 正则图上 E_0/n 的构造型上界（CI-greedy + 剥叶 + SA 精修）。

CI (collective influence, ell=1) 评分：s(v)=(deg(v)-1)*sum_{u in N(v)}(deg(u)-1)，
在"当前残余图"上每步取最大者删除、随后剥叶。相比 CoreHD（纯度）在大 d 正则图上
通常显著更优。证书一律经 decycling.statphys.sa.verify_fvs 的独立 DSU 验证。
"""
import heapq, json, sys, time
from pathlib import Path
from collections import deque

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.graphthy.graphs import sample_regular_edges, build_adj  # noqa: E402
from decycling.statphys.sa import greedy_fvs, sa_fvs, verify_fvs        # noqa: E402


def ci_fvs(adj, nv, ell=1):
    """CI-greedy + 剥叶的 FVS 构造（返回 S 列表）。懒删除堆 + 每次变更重入堆。"""
    deg = [len(adj[i]) for i in range(nv)]
    alive = [True] * nv
    n_rem = nv

    def score(v):
        if deg[v] < 2:
            return 0.0
        s = 0
        for u in adj[v]:
            if alive[u]:
                s += max(deg[u] - 1, 0)
        return (deg[v] - 1) * s

    heap = []
    for v in range(nv):
        if deg[v] >= 2:
            heap.append((-score(v), v, deg[v]))
    heapq.heapify(heap)
    dq = deque(i for i in range(nv) if deg[i] <= 1)
    S = []

    def dec(u):
        deg[u] -= 1
        if deg[u] <= 1:
            dq.append(u)

    while n_rem > 0:
        while dq:
            v = dq.popleft()
            if not alive[v] or deg[v] > 1:
                continue
            alive[v] = False
            n_rem -= 1
            for u in adj[v]:
                if alive[u]:
                    dec(u)
        if n_rem == 0:
            break
        v = -1
        while heap:
            ns, w, dg = heapq.heappop(heap)
            if not alive[w] or deg[w] < 2 or dg != deg[w]:
                if alive[w] and deg[w] >= 2 and dg != deg[w]:
                    heapq.heappush(heap, (-score(w), w, deg[w]))
                continue
            cur = -score(w)
            if abs(cur - ns) > 1e-12:
                heapq.heappush(heap, (cur, w, deg[w]))
                continue
            v = w
            break
        if v < 0:
            for w in range(nv):
                if alive[w] and deg[w] >= 2:
                    heapq.heappush(heap, (-score(w), w, deg[w]))
            continue
        alive[v] = False
        n_rem -= 1
        S.append(v)
        for u in adj[v]:
            if alive[u]:
                dec(u)
    return S


if __name__ == '__main__':
    d = 5
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    seeds = [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['1', '2'])]
    sweeps = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    out = []
    for sd in seeds:
        rng = np.random.default_rng(7000 + sd)
        t0 = time.time()
        ei, ej = sample_regular_edges(n, d, rng)
        adj = build_adj(n, ei, ej)
        t1 = time.time()
        G = greedy_fvs(adj, n)
        t2 = time.time()
        C = ci_fvs(adj, n)
        okC = verify_fvs(adj, n, C)
        t3 = time.time()
        best = C if len(C) < len(G) else G
        S = sa_fvs(adj, n, best, seed=sd, sweeps=sweeps, T0=1.5, T1=0.02, rebuild_every=15)
        okS = verify_fvs(adj, n, S)
        t4 = time.time()
        rec = dict(n=n, seed=sd, greedy=len(G), ci=len(C), sa=len(S),
                   g_ratio=len(G) / n, ci_ratio=len(C) / n, sa_ratio=len(S) / n,
                   ok_ci=bool(okC), ok_sa=bool(okS),
                   t=(t1 - t0, t2 - t1, t3 - t2, t4 - t3))
        out.append(rec)
        print('n=%d sd=%d greedy=%.4f CI=%.4f SA=%.4f  verify CI/SA=%s/%s  t=%.1f/%.1f/%.1f/%.1fs' % (
            n, sd, len(G) / n, len(C) / n, len(S) / n, okC, okS, t1 - t0, t2 - t1, t3 - t2, t4 - t3),
            flush=True)
    p = ROOT / 'logs' / ('r1704b_ci_d5_n%d.json' % n)
    p.write_text(json.dumps(out, indent=1), encoding='utf-8')
    print('saved', p)
