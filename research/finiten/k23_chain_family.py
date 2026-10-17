# -*- coding: utf-8 -*-
"""K_{2,3} 对称破缺族 + theta 链平移不变族（R291/R292/R293）: 不动点的显式 (γ,ρ) 参数化。

坐标 = cavity.ms_update 的 (γ,ρ) 消息（W=min(1,M,M-m*), γ'=1-W, ρ'=M-W）。

## 单块 K_{2,3} 对称破缺族（R291，逐边残差 0 精确，x∈(1/2,1)，能量 θ=1-x）
  普通 spoke O:  hub→O = (x,x),  O→hub = (1, x)
  特殊 spoke S:  hub→S = (1-x,x), S→hub = (1, 1-x)     ← 修正 R248: spoke→hub 的 m 分号

## theta 链（割点串联 K_{2,3}）平移不变族（R292/R293，内部 hub 度 6）
  对称 ansatz: hub→spoke=(a,b), spoke→hub=(c,d)
  解: m=min(a,b) ≤ 1/5 连续族 (a,b)=(1-4m, m), (c,d)=(1-m, m)
  θ(链 k 块)=(2k-1)m ⟹ θ/块=2m；loopy 从随机初值收敛到 m=1/5（θ/块=0.4）。
  m→0 成员 = (1,0) 全指向态（伪不动点，非 min-consistent）。

用法: python research/finiten/k23_chain_family.py
"""
import sys

import numpy as np

sys.path.insert(0, r"D:\Users\15272\Desktop\AI4MATH")


def build_chain(k):
    hub = k + 1
    n = hub + 3 * k
    adj = [[] for _ in range(n)]
    for i in range(k):
        a, b = i, i + 1
        for r in range(3):
            w = hub + 3 * i + r
            adj[a].append(w); adj[w].append(a)
            adj[b].append(w); adj[w].append(b)
    return n, adj, hub


def update(i, j, msg, adj):
    ins = [x for x in adj[i] if x != j]
    if not ins:
        return (1.0, 0.0)
    m = np.array([min(msg[(x, i)]) for x in ins])
    M = float(m.sum())
    cand = [m[t] for t, x in enumerate(ins) if msg[(x, i)][0] > 0.0]
    mstar = max(cand) if cand else 0.0
    W = min(1.0, M, M - mstar)
    return (1.0 - W, M - W)


def chain_family(k, m):
    """平移不变族消息：内部 hub→spoke=(1-4m, m)、边界 hub→spoke=(1-m, m)、
    spoke→hub=(1, m)。（spoke 度 2 发往 hub 只用另一 hub 一个输入 ⟹ W=0 ⟹ (1, m)）"""
    n, adj, hub = build_chain(k)
    msg = {}
    for i in range(n):
        for j in adj[i]:
            if i < hub:
                a = (1.0 - m, m) if (i == 0 or i == k) else (1.0 - 4.0 * m, m)
                msg[(i, j)] = a
            else:
                msg[(i, j)] = (1.0, m)
    return msg, adj


def single_block_family(x):
    """单块 K_{2,3} 对称破缺族：hubs 0,1; spoke 2 特殊, 3,4 普通。"""
    adj = [[] for _ in range(5)]
    for w in (2, 3, 4):
        for h in (0, 1):
            adj[h].append(w); adj[w].append(h)
    msg = {}
    for w in (2, 3, 4):
        special = (w == 2)
        for h in (0, 1):
            msg[(h, w)] = (1.0 - x, x) if special else (x, x)
            msg[(w, h)] = (1.0, 1.0 - x) if special else (1.0, x)
    return msg, adj


def residual(msg, adj):
    r = 0.0
    for (i, j) in msg:
        g, q = update(i, j, msg, adj)
        r = max(r, abs(g - msg[(i, j)][0]), abs(q - msg[(i, j)][1]))
    return r


def main():
    print('== 单块 K_{2,3} 对称破缺族（R291）==')
    for x in (0.6, 0.75, 0.9):
        msg, adj = single_block_family(x)
        print(f'  x={x}: 残差={residual(msg, adj):.2e}  θ=1-x={1-x}')
    print('== theta 链平移不变族（R292/R293）==')
    for k in (5, 10):
        for m in (0.1, 0.2):
            msg, adj = chain_family(k, m)
            print(f'  k={k} m={m}: 残差={residual(msg, adj):.2e}  θ/块~2m={2*m}')


if __name__ == '__main__':
    main()
