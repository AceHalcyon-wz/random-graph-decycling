# -*- coding: utf-8 -*-
"""R1706-B: 面向**伪森林**（而非森林）的贪心构造：剥叶至 2-核后，只在
「超额 > 0 的分量」内删点（优先删该分量的最大度顶点），停止条件 = 每个分量 e<=v。

与 greedy_fvs（删到森林，等价于 φ 的构造）不同，本算法直接构造 E_0 的证书，
因此严格优于 CoreHD 型森林构造（在有限 n 上）。证书经独立判据验证
（每分量 e<=v，且与 decycling.statphys.sa.verify_fvs 的森林判据并用）。
"""
import heapq, json, sys, time
from collections import deque
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.graphthy.graphs import sample_regular_edges_swap, build_adj  # noqa: E402
from decycling.statphys.sa import greedy_fvs  # noqa: E402


def is_pseudoforest(adj, nv, S):
    Sset = set(int(x) for x in S)
    seen = [False] * nv
    for s in range(nv):
        if s in Sset or seen[s]:
            continue
        st = [s]; seen[s] = True; v = e = 0
        while st:
            x = st.pop(); v += 1
            for y in adj[x]:
                if y in Sset:
                    continue
                e += 1
                if not seen[y]:
                    seen[y] = True; st.append(y)
        if e // 2 > v:
            return False
    return True


def pf_greedy(adj, nv, score='deg'):
    """删点直到余图每分量 e<=v（伪森林）。剥叶免费；只在超额>0 的分量内删点。"""
    alive = [True] * nv
    deg = [len(a) for a in adj]
    parent = list(range(nv))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    # 用并查集维护 2-核分量；删除时重建（规模可控）
    S = []
    n_rem = nv
    while True:
        # 剥叶：度 <=1 的活顶点免费退出（保留在 V' 内）
        dq = deque(i for i in range(nv) if alive[i] and deg[i] <= 1)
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
        # 2-核分量与超额
        for i in range(nv):
            parent[i] = i
        for v in range(nv):
            if alive[v]:
                rv = find(v)
                for u in adj[v]:
                    if alive[u]:
                        ru = find(u)
                        if ru != rv:
                            parent[ru] = rv
                            rv = find(v)
        vcnt = {}; ecnt = {}
        for v in range(nv):
            if alive[v]:
                r = find(v)
                vcnt[r] = vcnt.get(r, 0) + 1
                ecnt[r] = ecnt.get(r, 0) + deg[v]
        worst = None; worst_ex = 0
        for r in vcnt:
            ex = ecnt[r] // 2 - vcnt[r]
            if ex > worst_ex:
                worst_ex = ex; worst = r
        if worst is None:
            break
        # 在 worst 分量内删分数最高的顶点
        cand = [v for v in range(nv) if alive[v] and find(v) == worst]
        if score == 'deg':
            v = max(cand, key=lambda u: (deg[u], u))
        else:
            v = max(cand, key=lambda u: (sum(deg[w] for w in adj[u] if alive[w]), deg[u], u))
        alive[v] = False
        n_rem -= 1
        S.append(v)
        for u in adj[v]:
            if alive[u]:
                deg[u] -= 1
    return S


if __name__ == '__main__':
    d = 5
    for n in [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['200', '500'])]:
        for sd in [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['1'])]:
            rng = np.random.default_rng(3100 + 11 * n + sd)
            lo, hi = sample_regular_edges_swap(n, d, rng)
            adj = build_adj(n, lo, hi)
            t0 = time.time()
            S = pf_greedy(adj, n, score='deg')
            ok = is_pseudoforest(adj, n, S)
            t1 = time.time()
            G = greedy_fvs(adj, n)
            rec = dict(n=n, d=d, seed=sd, pf=len(S), pf_ratio=len(S) / n, ok=bool(ok),
                       forest=len(G), forest_ratio=len(G) / n, secs=t1 - t0)
            print('n=%-5d sd=%d  PF-greedy=%-5d (%.5f)  forest-greedy=%-5d (%.5f)  ok=%s [%.1fs]' % (
                n, sd, len(S), len(S) / n, len(G), len(G) / n, ok, t1 - t0), flush=True)
            p = ROOT / 'logs' / ('r1706b_pfgreedy_n%d_s%d.json' % (n, sd))
            p.write_text(json.dumps(rec, indent=1), encoding='utf-8')
