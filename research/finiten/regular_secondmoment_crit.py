# -*- coding: utf-8 -*-
"""第 180 轮 · 正则图二阶矩临界标度裁决（n=22/24，决定 P2 是否可达）。

## 动机
R175 比值 ~1.1-1.4 是方向性信号（ER 在同 n 范围 1.64->5.03 发散），但 n<=20
太小、临界 k* 处 X_k=0（nan）。本脚本用组合枚举（只枚举 |S|=k 子集，非 2^n）
推进到 n=22/24，在临界 k* 附近算 E[X^2]/E[X]^2 的标度：若 O(1) 则正则图自平均
（P2 可证），若随 n 增长则正则图也有图间涨落。

## 方法
d=4 正则图（拒绝采样），组合枚举 |S|=k 子集得 X_k（精确），跨图算
E[X^2]/E[X]^2。k 取临界 k*≈⌈0.666n⌉ 及其邻域（含 X_k 可能为 0 的 k）。

用法: python research/finiten/regular_secondmoment_crit.py
"""
import os
import sys
from itertools import combinations

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out          # noqa: E402
from decycling import graphs as GR               # noqa: E402

OUT = _out("finiten", "regular_secondmoment_crit.json")


def forest_sizes(n, u, v, k):
    """组合枚举所有 |S|=k 子集，返回 X_k = #{S 无圈}。"""
    adj = [set() for _ in range(n)]
    for a, b in zip(u, v):
        adj[a].add(b)
        adj[b].add(a)
    cnt = 0
    for S in combinations(range(n), k):
        Sset = set(S)
        # DFS 检测 G[S] 无圈
        seen = set()
        ok = True
        for s in S:
            if s in seen:
                continue
            stack = [(s, -1)]
            seen.add(s)
            while stack and ok:
                x, p = stack.pop()
                for b in adj[x]:
                    if b not in Sset:
                        continue
                    if b == p:
                        continue
                    if b in seen:
                        ok = False
                        break
                    seen.add(b)
                    stack.append((b, x))
        if ok:
            cnt += 1
    return cnt


def main():
    d = 4
    b = 0.33389
    kstar = 1.0 - b
    print(f"d={d} 临界 k*/n={kstar:.4f}")
    rows = {}
    for n, ks, seeds in ((22, (13, 14, 15), 10), (24, (15, 16, 17), 6)):
        for k in ks:
            xs = []
            for sd in range(seeds):
                rng = np.random.default_rng(3000 + sd)
                u, v = GR.sample_regular_edges(n, d, rng)
                xs.append(forest_sizes(n, u, v, k))
            xs = np.array(xs, dtype=np.float64)
            m = xs.mean()
            ratio = float((xs ** 2).mean() / m ** 2) if m > 0 else float("nan")
            rows[f"n{n}_k{k}"] = dict(n=n, k=k, seeds=seeds, mean=m,
                                      ratio=ratio)
            print(f"  n={n} k={k} (k/n={k/n:.3f}): E[X]={m:.3g} "
                  f"ratio={ratio:.3f}", flush=True)
    rows["meta"] = dict(d=d, b=b, note="正则图二阶矩临界标度（组合枚举）")
    with open(OUT, "w", encoding="utf-8") as f:
        import json
        json.dump(rows, f, indent=1, ensure_ascii=False)
    print(f"-> {OUT}")


if __name__ == "__main__":
    main()
