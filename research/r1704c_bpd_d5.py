# -*- coding: utf-8 -*-
"""R1704-C: d=5 正则图上 E_0/n 的 BP-优先贪心证书（BPD 变体）+ 伪森林独立验证。

思路：用 β=15.5 的实例 BP 边际 p_del 作优先级（而非度数），贪心删除 + 剥叶，
余图用**独立**伪森林判据（每分量 e<=v）验证。输出 |S|/n，与纯度贪心 greedy_fvs
（≈CoreHD，u_reg(5)=0.41105）对照。
"""
import heapq, json, sys, time
from collections import deque
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.graphthy.graphs import sample_regular_edges_swap  # noqa: E402
from decycling.statphys.cavity import instance_bp_build, instance_bp_run  # noqa: E402
from decycling.statphys.sa import greedy_fvs, verify_fvs  # noqa: E402


def vertex_empty_prob(g, q0, qR, beta):
    n, src, dst, start = g["n"], g["src"], g["dst"], g["start"]
    Q = np.maximum(q0 + qR, 1e-300)
    lnQ = np.log(Q)
    r = (1.0 - q0) / Q
    Tsum = np.zeros(n)
    Rsum = np.zeros(n)
    np.add.at(Tsum, dst, lnQ)
    np.add.at(Rsum, dst, r)
    w0 = np.exp(-beta)
    wR = np.exp(Tsum)
    wX = wR * Rsum
    return w0 / np.maximum(w0 + wR + wX, 1e-300)


def prio_greedy(adj, nv, prio):
    """按 prio 降序贪心删除 + 剥叶；返回删除集 S。"""
    alive = [True] * nv
    deg = [len(a) for a in adj]
    n_rem = nv
    heap = [(-prio[v], v, deg[v]) for v in range(nv) if deg[v] >= 2]
    heapq.heapify(heap)
    dq = deque(i for i in range(nv) if deg[i] <= 1)
    S = []
    while n_rem > 0:
        while dq:
            v = dq.popleft()
            if not alive[v] or deg[v] > 1:
                continue
            alive[v] = False
            n_rem -= 1
            for u in adj[v]:
                if alive[u]:
                    deg[u] -= 1
                    if deg[u] <= 1:
                        dq.append(u)
        if n_rem == 0:
            break
        v = -1
        while heap:
            ns, w, dg = heapq.heappop(heap)
            if not alive[w] or deg[w] < 2:
                continue
            if dg != deg[w]:
                heapq.heappush(heap, (-prio[w], w, deg[w]))
                continue
            v = w
            break
        if v < 0:
            alive_left = [i for i in range(nv) if alive[i] and deg[i] >= 2]
            if not alive_left:
                break
            v = max(alive_left, key=lambda i: prio[i])
        alive[v] = False
        n_rem -= 1
        S.append(v)
        for u in adj[v]:
            if alive[u]:
                deg[u] -= 1
                if deg[u] <= 1:
                    dq.append(u)
    return S


def is_pseudoforest(adj, nv, S):
    """独立验证：V\\S 的每个连通分量满足 e<=v（等价于每分量至多一个圈）。"""
    sset = set(int(x) for x in S)
    seen = [False] * nv
    for s in range(nv):
        if s in sset or seen[s]:
            continue
        stack = [s]
        seen[s] = True
        v_cnt = 0
        e_cnt = 0
        while stack:
            x = stack.pop()
            v_cnt += 1
            for y in adj[x]:
                if y in sset:
                    continue
                e_cnt += 1
                if not seen[y]:
                    seen[y] = True
                    stack.append(y)
        if e_cnt // 2 > v_cnt:
            return False
    return True


if __name__ == '__main__':
    d = 5
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    seeds = [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['1'])]
    beta = float(sys.argv[3]) if len(sys.argv) > 3 else 15.5
    out = []
    for sd in seeds:
        rng = np.random.default_rng(9000 + sd)
        t0 = time.time()
        lo, hi = sample_regular_edges_swap(n, d, rng)
        u = lo.astype(np.int64)
        v = hi.astype(np.int64)
        adj = [[] for _ in range(n)]
        for a, b in zip(u, v):
            adj[int(a)].append(int(b))
            adj[int(b)].append(int(a))
        t1 = time.time()
        g = instance_bp_build(n, u, v)
        q0, qR, iters, diff, conv = instance_bp_run(g, beta, seed=sd, damp=0.4)
        p_del = vertex_empty_prob(g, q0, qR, beta)
        t2 = time.time()
        G = greedy_fvs(adj, n)
        S = prio_greedy(adj, n, p_del)
        okS = is_pseudoforest(adj, n, S)
        okG = verify_fvs(adj, n, G)
        t3 = time.time()
        rec = dict(n=n, seed=sd, beta=beta, greedy=len(G), bpd=len(S),
                   g_ratio=len(G) / n, b_ratio=len(S) / n,
                   ok_g=bool(okG), ok_b=bool(okS), conv=bool(conv), bp_iters=int(iters),
                   t=(t1 - t0, t2 - t1, t3 - t2))
        out.append(rec)
        print('n=%d sd=%d beta=%.1f conv=%s | greedy=%.4f  BP-prio=%.4f  pseudoforest=%s  t=%.1f/%.1f/%.1f' % (
            n, sd, beta, conv, len(G) / n, len(S) / n, okS, t1 - t0, t2 - t1, t3 - t2), flush=True)
    p = ROOT / 'logs' / ('r1704c_bpd_d5_n%d.json' % n)
    p.write_text(json.dumps(out, indent=1), encoding='utf-8')
    print('saved', p)
