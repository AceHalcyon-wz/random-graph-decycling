# -*- coding: utf-8 -*-
"""
R760  F15-D：2-跳"损伤感知"贪心评分族（读邻居度数的非度规则）

动机（R759 的精确记账恒等式）：Σ_{v∈S}(d_v(Γ_v) − k_v(Γ_v)) = r(G) 对**任何**合法 S 成立
⟹ |S| = r(G)/⟨d_v − k_v⟩，故最小化 |S| ⟺ 最大化删除序列的平均动态度。
删 v 会使其**每个存活邻居**的度 −1（损伤 d_v），故理想评分应惩罚"损伤强候选（高度邻居）"：
    score(v) = d_v − γ·#{u ~ v 存活 : d_u ≥ J}
（d_v 与"损伤条数 d_v"同量，故必须用**非均匀权重**才有区分度——这正是本实验要检验的。）

证书纪律（D-47，本脚本首版曾因堆逻辑丢顶点给出 k/n=0.0911 < ℓ(3)=0.12416 而被抓出）：
  ① 独立并查集核验补集无圈 ② 与严格下界 ℓ(3)=0.12416 做相容性检查 ③ 删除集用显式计数。
"""
import os, sys, json, heapq
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, ROOT)
from decycling.graphthy import graphs as G  # noqa
import importlib.util
sp = importlib.util.spec_from_file_location("oa", os.path.join(HERE, "orient_anneal.py"))
oa = importlib.util.module_from_spec(sp); sp.loader.exec_module(oa)

ELL3 = 0.12416  # 严格下界 ℓ(3)（§0 锁定常数表）


def score_greedy(n, ei, ej, mode="base", J=4.0, gamma=1.0, look=8):
    alive, ae, n_core, m_core, dc = G.two_core_np(n, ei, ej)
    deg = dc.astype(np.int64).copy()
    alive = alive.copy()
    src = np.concatenate([ei, ej])
    cnt = np.bincount(src, minlength=n)
    start = np.zeros(n + 1, dtype=np.int64); np.cumsum(cnt, out=start[1:])
    order = np.argsort(src, kind="stable")
    nbrv = np.concatenate([ej, ei])[order]
    heap = [(-int(deg[v]), int(v)) for v in np.flatnonzero(alive)]
    heapq.heapify(heap)
    deleted = np.zeros(n, dtype=bool)

    def val(v):
        if mode == "base":
            return float(deg[v])
        nb = nbrv[start[v]:start[v + 1]]
        nb = nb[alive[nb] & ~deleted[nb]]
        w = int((deg[nb] >= J).sum())
        return float(deg[v]) - gamma * w

    ndel = 0
    while True:
        cands = []
        while heap and len(cands) < look:
            d, v = heapq.heappop(heap)
            if deleted[v]:
                continue
            if -d != deg[v]:
                heapq.heappush(heap, (-int(deg[v]), v))
                continue
            if deg[v] <= 1:
                heapq.heappush(heap, (-int(deg[v]), v))   # 回推，绝不丢顶点（D-47）
                break
            cands.append(v)
        if not cands:
            break
        v = max(cands, key=val)
        for w in cands:
            if w != v:
                heapq.heappush(heap, (-int(deg[w]), w))
        if deg[v] <= 1:
            break
        deleted[v] = True
        ndel += 1
        st = list(nbrv[start[v]:start[v + 1]])
        while st:
            u = int(st.pop())
            if deleted[u] or not alive[u]:
                continue
            deg[u] -= 1
            if deg[u] <= 1:
                alive[u] = False
                for w in nbrv[start[u]:start[u + 1]]:
                    if alive[w] and not deleted[w]:
                        st.append(int(w))
    return deleted, ndel


def main():
    ns = [int(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else ["100000"])]
    c = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
    seeds = [int(x) for x in (sys.argv[3].split(",") if len(sys.argv) > 3 else ["1"])]
    out = []
    for n in ns:
        for seed in seeds:
            rng = np.random.default_rng(seed)
            ei, ej = G.sample_er_edges(n, c, rng)
            for mode, J, gm in [("base", 0, 0), ("gap", 4, 1), ("gap", 5, 1), ("gap", 6, 1),
                                ("gap", 5, 0.5), ("rev", 5, -1)]:
                dele, k = score_greedy(n, ei, ej, mode, J, gm)
                ok, mxc, ncyc = oa.verify(n, ei, ej, ~dele)
                comp_ok = (k / n) >= ELL3 - 1e-9
                r = dict(n=n, c=c, seed=seed, mode=mode, J=J, gamma=gm, k=k, k_n=round(k / n, 5),
                         forest_ok=bool(ok), maxcyc=int(mxc), compat_ok=bool(comp_ok))
                out.append(r)
                print(json.dumps(r), flush=True)
    p = os.path.join(ROOT, "decycling_results", "finiten", "score_greedy.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=1)
    print("saved", p)


if __name__ == "__main__":
    main()
