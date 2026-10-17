# -*- coding: utf-8 -*-
"""R740 F15 探针：CoreHD 删除集 + 局部反删 boost 的密度测量（上界侧决定性实验）。

目的：u_inf(c)（度基流体最优上界）与 theta_RS 的缺口 0.006（c=3）被判定为"非度信息"
（R448/R453）。F15（R737）的核心问题：**构造成本还能否用"非度信息的局部规则"压低**？
本脚本测最基础的 boost —— 对 CoreHD（逐点删当前核最大度 + 立即剥叶）所得删除集 S 做
**贪心反删最小化**（v 的已留邻居在当前森林中落在 ≥2 个分量或 ≤1 个邻居 ⟹ 反删 v 不成环）。

判据：反删增益/n → 0 ⟹ 局部最小化不能闭合 0.006，F15 须用更强机制；→ 常数 g>0 ⟹
CoreHD 之上立刻有显式上界改进 u_inf − g（可发表增量）。

**证书纪律**：S0（CoreHD）与 S1（最小化后）都必须经**独立并查集**验证"补集为森林"，
且 S 的规模必须 ≥ 严格下界 ℓ(3)=0.12416（否则是 bug——本脚本首版即因此被抓出
CoreHD 堆陈旧项丢失顶点的 bug，D-47）。

用法: python research/finiten/corehd_minimize_boost.py [c] [n1,n2,...] [seeds]
"""
import sys, json, heapq
import numpy as np

sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from decycling.graphthy.graphs import sample_er_edges


def build_adj(n, eu, ev):
    adj = [[] for _ in range(n)]
    for a, b in zip(eu.tolist(), ev.tolist()):
        adj[a].append(b)
        adj[b].append(a)
    return adj


def corehd_delete(n, eu, ev):
    """逐点删当前核最大度 + 立即剥叶；返回 (deleted 数组, isdeleted 布尔)。
    注意 `alive` 语义 = "仍在核内"，**不是** "被保留"；被剥掉的顶点是被保留的（免费）。"""
    deg = np.zeros(n, dtype=np.int32)
    np.add.at(deg, eu, 1)
    np.add.at(deg, ev, 1)
    adj = build_adj(n, eu, ev)
    alive = np.ones(n, dtype=bool)

    def peel(start):
        st = list(start)
        while st:
            v = st.pop()
            if not alive[v] or deg[v] > 1:
                continue
            alive[v] = False
            for w in adj[v]:
                if alive[w]:
                    deg[w] -= 1
                    if deg[w] <= 1:
                        st.append(w)

    peel([i for i in range(n) if deg[i] <= 1])
    heap = [(-int(deg[i]), i) for i in range(n) if alive[i]]
    heapq.heapify(heap)
    deleted = []
    isdeleted = np.zeros(n, dtype=bool)
    while heap:
        d, v = heapq.heappop(heap)
        if not alive[v]:
            continue
        if -d != int(deg[v]):                    # D-47：陈旧项必须回推
            heapq.heappush(heap, (-int(deg[v]), v))
            continue
        alive[v] = False
        isdeleted[v] = True
        deleted.append(v)
        newly = []
        for w in adj[v]:
            if alive[w]:
                deg[w] -= 1
                if deg[w] <= 1:
                    newly.append(w)
        peel(newly)
        for w in adj[v]:
            if alive[w] and deg[w] >= 2:
                heapq.heappush(heap, (-int(deg[w]), w))
    return np.array(deleted, dtype=np.int32), isdeleted


def verify_forest(n, eu, ev, kept):
    """独立并查集验证 kept 诱导子图无圈。返回 (ok, E_kept, comps, kept_count)。"""
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    E = 0
    for a, b in zip(eu.tolist(), ev.tolist()):
        if kept[a] and kept[b]:
            E += 1
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
    roots = set()
    kc = 0
    for i in range(n):
        if kept[i]:
            roots.add(find(i))
            kc += 1
    return (E <= kc - len(roots)), E, len(roots), kc


def minimize(n, eu, ev, deleted, alive):
    """贪心反删（逆删除序）。返回 (kept 数组, 最终删除集大小)。"""
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    adj = build_adj(n, eu, ev)
    kept = alive.copy()
    for a, b in zip(eu.tolist(), ev.tolist()):
        if kept[a] and kept[b]:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
    k = 0
    for v in reversed(deleted.tolist()):
        roots = set()
        dnei = 0
        for w in adj[v]:
            if kept[w]:
                dnei += 1
                roots.add(find(w))
        # 反删 v 不成环 ⟺ v 的**全部**已留邻居两两落在不同分量（含 dnei=0）
        if len(roots) == dnei:
            kept[v] = True
            for w in adj[v]:                      # 关键：v 自身必须并入其邻居分量
                if kept[w]:
                    rv, rw = find(v), find(w)
                    if rv != rw:
                        parent[rv] = rw
        else:
            k += 1
    return kept, k


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    ns = [int(x) for x in (sys.argv[2].split(',') if len(sys.argv) > 2 else ['20000', '60000', '150000'])]
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    res = {"c": c, "runs": []}
    for n in ns:
        for s in range(seeds):
            rng = np.random.default_rng(1000 + s)
            eu, ev = sample_er_edges(n, c, rng)
            delv, isdel = corehd_delete(n, eu, ev)
            kept0 = ~isdel
            ok0, E0, C0, K0 = verify_forest(n, eu, ev, kept0)
            kept1, k1 = minimize(n, eu, ev, delv, kept0)
            ok1, E1, C1, K1 = verify_forest(n, eu, ev, kept1)
            k0 = len(delv)
            assert ok0 and ok1, (ok0, ok1, n, s)
            res["runs"].append({"n": n, "seed": s, "m": int(len(eu)), "corehd": k0,
                                "corehd_density": k0 / n, "minimized": k1,
                                "min_density": k1 / n, "gain": k0 - k1,
                                "gain_density": (k0 - k1) / n, "fs_ok": True})
            print(f"n={n:7d} s={s} m={len(eu):7d} | S0: k={k0:6d} ({k0/n:.5f}) forest=OK | "
                  f"S1: k={k1:6d} ({k1/n:.5f}) forest=OK | gain={k0-k1:6d} ({(k0-k1)/n:.2e})")
    p = out_path("finiten", "corehd_minimize_boost.json")
    with open(p, "w") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
