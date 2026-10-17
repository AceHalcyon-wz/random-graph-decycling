# -*- coding: utf-8 -*-
"""R655b: 确认 n=1600 girth=1 是真实单分支自环还是 bug。"""
import sys
from collections import defaultdict
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.graphthy import graphs as gph
from research.finiten.skeleton_girth import skeleton_girth, girth_G


def main():
    rng = np.random.default_rng(20260907)
    n = 1600
    for inst in range(20):
        ei, ej = gph.sample_er_edges(n, 3.0, rng)
        alive, _, _, _, deg_core = gph.two_core_np(n, ei, ej)
        cei, cej = ei[alive[ei] & alive[ej]], ej[alive[ei] & alive[ej]]
        adj = defaultdict(list)
        for a, b in zip(cei.tolist(), cej.tolist()):
            adj[a].append(b); adj[b].append(a)
        alive_ids = [v for v in range(n) if alive[v]]
        gh_val, B = skeleton_girth(adj, deg_core, alive_ids)
        if gh_val == 1:
            # 打印骨架自环: 找单分支顶点 v 的度-2 环
            deg = {v: len(adj[v]) for v in alive_ids}
            branch = [v for v in alive_ids if deg[v] >= 3]
            deg2 = [v for v in alive_ids if deg[v] == 2]
            print(f"实例 {inst}: girth=1, 分支数={len(branch)}, 度2数={len(deg2)}")
            # 找单分支自环: 分支顶点 v 的两条度-2 路径回到 v
            # 简化: 检查是否有分支顶点 v 的度-2 邻居链
            found = False
            for v in branch:
                nb2 = [w for w in adj[v] if deg.get(w) == 2]
                if len(nb2) >= 2:
                    # v 有 >=2 个度-2 邻居, 可能形成自环
                    found = True
                    print(f"  分支顶点 {v} 度={deg[v]}, 度-2 邻居数={len(nb2)}")
            print(f"  找到单分支自环候选: {found}")
            break


if __name__ == "__main__":
    main()
