# -*- coding: utf-8 -*-
"""R641b: ER 2-核 δ=2 短环数（骨架 girth=2 环）的期望/方差 —— min δ=2 a.a.s. 的二阶矩。

δ=2 短环 = 恰 2 个分支顶点(度>=3) + 若干度-2 顶点的环。最短 = 三角(2分支+1度2)。
本脚本对 ER c=3 2-核测: ①骨架 girth=2 的环数期望/方差(Paley-Zygmund ⟹ a.a.s.); 
②最小 δ=2 环(三角/四环)计数。
用法: python research/finiten/delta2_cycle_count.py [c] [n]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path


def er_2core(n, c, rng):
    # 生成 ER 图 + 剥叶到 2-核
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < c / n:
                adj[i].append(j); adj[j].append(i)
    # 剥叶
    deg = [len(a) for a in adj]
    from collections import deque
    q = deque(i for i in range(n) if deg[i] <= 1)
    removed = set()
    while q:
        v = q.popleft()
        if v in removed:
            continue
        removed.add(v)
        for w in adj[v]:
            if w not in removed:
                deg[w] -= 1
                if deg[w] <= 1:
                    q.append(w)
    core = [i for i in range(n) if i not in removed]
    return adj, core


def skeleton_girth2_count(adj, core):
    # 分支顶点(度>=3) + 度-2 顶点(核心内)
    deg = {v: sum(1 for w in adj[v] if w in set(core)) for v in core}
    core_set = set(core)
    branch = [v for v in core if deg[v] >= 3]
    deg2 = [v for v in core if deg[v] == 2]
    bset = set(branch)
    # δ=2 环 = 骨架 girth=2: 两分支顶点间两条内部不交的度-2 路径
    # 近似: 数"含恰 2 分支顶点的短环" (长度 3/4)
    # 三角: 2 分支 + 1 度2; 四环: 2 分支 + 2 度2
    cnt_tri = 0; cnt_sq = 0
    for v in branch:
        nb = [w for w in adj[v] if w in core_set]
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                a, b = nb[i], nb[j]
                # a-v-b 与 a,b 是否构成三角(a,b 相邻)
                if b in adj[a]:
                    # 三角 a-v-b, 需恰 2 分支(v 分支, a/b 中恰 1 分支)
                    if (deg[a] >= 3) + (deg[b] >= 3) + 1 == 2:
                        cnt_tri += 1
                # 四环 a-v-b + a-x-b (x 度2)
                for x in adj[a]:
                    if x in core_set and x != v and x != b and x in adj[b] and deg[x] == 2:
                        if (deg[a] >= 3) + (deg[b] >= 3) + 1 == 2:
                            cnt_sq += 1
    return cnt_tri, cnt_sq, len(branch), len(deg2)


def main():
    c = 3.0
    res = {}
    for n in (100, 200, 400):
        tri = []; sq = []; nb = []; nd2 = []
        for seed in range(20):
            rng = np.random.default_rng(seed)
            adj, core = er_2core(n, c, rng)
            t, s, b, d2 = skeleton_girth2_count(adj, core)
            tri.append(t); sq.append(s); nb.append(b); nd2.append(d2)
        tri = np.array(tri); sq = np.array(sq)
        print(f"n={n}: E[δ=2三角]={tri.mean():.2f} var={tri.var():.2f} | "
              f"E[δ=2四环]={sq.mean():.2f} var={sq.var():.2f} | "
              f"E[分支]={np.mean(nb):.1f} E[度2]={np.mean(nd2):.1f} | "
              f"P(存在δ=2短环)={(tri+sq>0).mean():.3f}")
        res[str(n)] = {"tri_mean": float(tri.mean()), "tri_var": float(tri.var()),
                       "sq_mean": float(sq.mean()), "sq_var": float(sq.var()),
                       "P_exists": float((tri + sq > 0).mean())}
    p = out_path("finiten", "delta2_cycle_count.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
