# -*- coding: utf-8 -*-
"""
贪心 + 硬约束模拟退火基态采样 (支柱三).

硬约束 "活动集 = 森林": 并查集保守激活、失活恒有效; 配贪心剥叶 + 最大度
初值与几何降温. 证书一律经独立并查集无圈性验证.
"""
import heapq
import math
from collections import deque

import numpy as np


def greedy_fvs(adj, nv):
    """返回 S: 反复剥叶; 无叶可剥时删当前最大度顶点入 S, 直至所有顶点被移除.
    懒删除堆: 度数每次变化重新入堆 (旧条目弹出时按当前度数校验), 保证堆永不提前耗尽.
    正确性: 任一圈的第一个死亡顶点必经 S 通道 (剥叶时其圈上邻居均存活, 度>=2),
    故 V\\S 诱导子图无圈, S 是有效 FVS."""
    deg = [len(a) for a in adj]
    alive = [True] * nv
    dq = deque(i for i in range(nv) if deg[i] <= 1)
    heap = [(-deg[i], i) for i in range(nv) if deg[i] >= 2]
    heapq.heapify(heap)
    S = []
    n_rem = nv

    def relax(u):
        deg[u] -= 1
        if deg[u] <= 1:
            dq.append(u)
        else:
            heapq.heappush(heap, (-deg[u], u))

    while n_rem > 0:
        while dq:
            v = dq.popleft()
            if not alive[v] or deg[v] > 1:
                continue
            alive[v] = False
            n_rem -= 1
            for u in adj[v]:
                if alive[u]:
                    relax(u)
        if n_rem == 0:
            break
        v = -1
        while heap:
            nd, w = heapq.heappop(heap)
            if alive[w] and -nd == deg[w] and deg[w] >= 2:
                v = w
                break
        if v < 0:
            v = next(i for i in range(nv) if alive[i])  # 不可达, 安全兜底
        alive[v] = False
        S.append(v)
        n_rem -= 1
        for u in adj[v]:
            if alive[u]:
                relax(u)
    return S


def verify_fvs(adj, nv, S):
    """独立验证: V\\S 诱导子图为森林. DSU 逐边并查, 端点同根即存在圈."""
    sset = set(int(x) for x in S)
    parent = list(range(nv))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i in range(nv):
        if i in sset:
            continue
        for j in adj[i]:
            if j > i and j not in sset:
                ri, rj = find(i), find(j)
                if ri == rj:
                    return False
                parent[ri] = rj
    return True


def sa_fvs(adj, nv, S0, seed, sweeps=300, T0=1.5, T1=0.02, rebuild_every=15):
    """硬约束 SA: active 集始终保持森林.
    激活 u 有效 <=> u 的 active 邻居两两处于不同 DSU 分量 (DSU 过并近似, 只会保守拒绝).
    去激活 w 永远有效 (森林减点仍是森林); 分裂计数精确: comp += deg_act(w)-1.
    """
    rng = np.random.default_rng(seed)
    active = np.ones(nv, dtype=bool)
    for v in S0:
        active[v] = False
    deg_act = [0] * nv
    for v in range(nv):
        if active[v]:
            deg_act[v] = sum(1 for u in adj[v] if active[u])
    parent = list(range(nv))

    def find(x):
        r = x
        while parent[r] != r:
            r = parent[r]
        while parent[x] != r:
            parent[x], x = r, parent[x]
        return r

    def rebuild():
        for i in range(nv):
            parent[i] = i
        for v in range(nv):
            if active[v]:
                rv = find(v)
                for u in adj[v]:
                    if active[u]:
                        ru = find(u)
                        if ru != rv:
                            parent[ru] = rv
                        rv = find(v)
        # 独立验证 (非同义反复): v - e == #DSU 分量 ⟺ active 诱导子图无圈
        roots = set()
        for v in range(nv):
            if active[v]:
                roots.add(find(v))
        assert v_act - e_act == len(roots), "forest invariant violated (independent DSU count)"

    S = set(int(v) for v in S0)
    e_act = sum(deg_act) // 2
    v_act = nv - len(S)
    comp_cnt = v_act - e_act  # 森林不变式: comp = v - e
    rebuild()

    def deactivate(w):
        nonlocal e_act, v_act, comp_cnt
        S.add(w)
        active[w] = False
        k = deg_act[w]
        e_act -= k
        v_act -= 1
        comp_cnt += k - 1
        for u in adj[w]:
            if active[u]:
                deg_act[u] -= 1

    def can_activate(u):
        roots = set()
        for x in adj[u]:
            if active[x]:
                r = find(x)
                if r in roots:
                    return False
                roots.add(r)
        return True

    def do_activate(u):
        nonlocal e_act, v_act, comp_cnt
        active[u] = True
        S.discard(u)
        k = 0
        for x in adj[u]:
            if active[x]:
                deg_act[x] += 1
                k += 1
        deg_act[u] = k
        e_act += k
        v_act += 1
        comp_cnt += 1 - k
        ru = find(u)
        for x in adj[u]:
            if active[x]:
                rx = find(x)
                if rx != ru:
                    parent[rx] = ru
                ru = find(u)

    best = len(S)
    best_S = list(S)
    for sw in range(sweeps):
        T = T0 * (T1 / T0) ** (sw / max(1, sweeps - 1))
        S_list = list(S)
        rr = rng.random(nv)
        for step in range(nv):
            x = rr[step]
            if x < 0.35 and len(S_list) > 0:
                # swap: 去激活随机 active w, 尝试激活随机 u in S
                u = S_list[int(rng.integers(len(S_list)))]
                w = int(rng.integers(nv))
                if not active[w]:
                    continue
                deactivate(w)
                if (not active[u]) and can_activate(u):
                    do_activate(u)
                else:
                    if rng.random() < math.exp(-1.0 / T):
                        pass  # 保留 w 的删除
                    else:
                        do_activate(w)  # 恢复: 恒有效 (分裂出的分量互异)
            elif x < 0.75 and len(S_list) > 0:
                u = S_list[int(rng.integers(len(S_list)))]
                if (not active[u]) and can_activate(u):
                    do_activate(u)
            else:
                w = int(rng.integers(nv))
                if active[w] and rng.random() < math.exp(-1.0 / T):
                    deactivate(w)
        cur = len(S)
        if cur < best:
            best = cur
            best_S = list(S)
        if (sw + 1) % rebuild_every == 0:
            rebuild()
            assert v_act - e_act == comp_cnt, "forest invariant violated"
    rebuild()
    assert v_act - e_act == comp_cnt, "forest invariant violated at end"
    return best_S
