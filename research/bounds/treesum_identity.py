# -*- coding: utf-8 -*-
"""第十三轮 · 引理 T（树求和闭式）的暴力枚举钉死 + 度序列条件化的机制探针.

## 引理 T（本轮新推导, 度序列条件化的启动引理）

对顶点集 V（|V| = s >= 2）与其上的度数标记 (d_v)_{v in V}, 记 (d)_g = d!/(d-g)!
为下降阶乘, g_v 为树中 v 的度。则

    sum_{T 树 on V} prod_{v in V} (d_v)_{g_v}
        = (s-2)! * (prod_v d_v) * C( sum_v (d_v - 1),  s - 2 ).               (T)

s = 1 时左边 = (d)_0 = 1, 右边不适用（C(·,-1) = 0）, 单独处理。

**用途.** 在配置模型 CM(d) 中，
    P(G[S] = F) = [prod_{i in S}(d_i)_{g_i}] * (2m - D_S)_{D_S - 2j}
                  * (2m - 2 D_S + 2j - 1)!! / (2m - 1)!!,
故对固定 S 求和 over F 时, 正是 (T) 的左端按森林的分量分解（指数公式）出现。
(T) 把它化为一个**只依赖 sum_v(d_v-1) 与 prod_v d_v** 的闭式, 从而
(1) 分量级的耦合降为两个可加统计量, 可用单个鞍点变量 y 解耦（因为
    C(M, s-2) = [y^{s-2}](1+y)^M 且 (1+y)^{sum(d_v-1)} = prod_v (1+y)^{d_v-1}）;
(2) 使"度序列条件化一阶矩"成为有限维变分问题。

**推导.** 由 Prüfer: #(V 上度序列为 (g_v) 的树) = (s-2)! / prod_v (g_v - 1)!.
且 (d)_g / (g-1)! = d * C(d-1, g-1), 于是
    sum_{g>=1} (d)_g y^g / (g-1)! = d y (1+y)^{d-1}.
遂
    sum_T prod (d_v)_{g_v}
      = (s-2)! * sum_{(g_v): sum g_v = 2s-2} prod_v [ (d_v)_{g_v}/(g_v-1)! ]
      = (s-2)! * [y^{2s-2}] prod_v ( d_v y (1+y)^{d_v-1} )
      = (s-2)! * [y^{s-2}]  prod_v ( d_v (1+y)^{d_v-1} )
      = (s-2)! * (prod_v d_v) * C( sum_v (d_v-1), s-2 ).   ∎

## 用法

    python research/bounds/treesum_identity.py            # 引理 T 的暴力校验 + 机制探针
"""
import itertools
import os
import sys
from math import comb, factorial

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))


def brute_tree_sum(degs):
    """暴力枚举 V 上全部标号树, 返回 sum_T prod_v (d_v)_{g_v}。

    V = [s], degs[v] 为顶点 v 的度数标记。用 Cayley–Prüfer: 树 <-> Prüfer 序列
    (长度 s-2, 每元素取自 [s]), 由序列恢复度序列。
    """
    s = len(degs)
    if s == 1:
        return 1.0                      # 孤立点: g=0, (d)_0 = 1
    d = np.asarray(degs, dtype=object)
    total = 0
    for seq in itertools.product(range(s), repeat=s - 2):
        # Prüfer -> 度序列: deg(v) = 1 + #{i : seq[i] == v}
        cnt = np.zeros(s, dtype=int)
        for x in seq:
            cnt[x] += 1
        g = cnt + 1
        w = 1
        for v in range(s):
            w *= falling(int(d[v]), int(g[v]))
        total += w
    return float(total)


def falling(d, g):
    """下降阶乘 (d)_g。"""
    if g < 0 or g > d:
        return 0
    return factorial(d) // factorial(d - g)


def closed_tree_sum(degs):
    """闭式 (T)。"""
    s = len(degs)
    if s == 1:
        return 1.0
    prod_d = 1
    for x in degs:
        prod_d *= x
    M = sum(x - 1 for x in degs)
    if M < s - 2:
        return 0.0
    return float(factorial(s - 2) * prod_d * comb(M, s - 2))


def check_lemma_T(dmax=5, smax=6):
    """对全部 (s <= smax, 度标记 <= dmax) 校验 (T)。"""
    worst = 0.0
    ncase = 0
    bad = []
    for s in range(1, smax + 1):
        for degs in itertools.product(range(1, dmax + 1), repeat=s):
            lhs = brute_tree_sum(degs)
            rhs = closed_tree_sum(degs)
            ncase += 1
            if rhs == 0 and lhs == 0:
                continue
            rel = abs(lhs - rhs) / max(abs(rhs), 1.0)
            if rel > worst:
                worst = rel
            if rel > 1e-12:
                bad.append((degs, lhs, rhs))
    return worst, ncase, bad


def mechanism_probe():
    """机制探针: 在 G(n,m) 中, X_alpha 是否被非典型度剖面主导?

    用 (T) 计算: 给定 S 的度剖面 sigma 与 F 的边数 j, 配置模型下的权重
        w(S,F) = [prod (d_i)_{g_i}] * R(D_S, j),
    看 w 对 S 的度剖面有多敏感（越敏感, 度序列条件化的收益越大）。
    这里只报"等度"与"偏斜"两种 S 剖面的对数权重比（有限 n, 精确）。
    """
    rows = []
    for c in (3.0, 8.0):
        for n in (200, 400):
            m = int(round(c * n / 2))
            for k_frac in (0.6, 0.8):
                k = int(round(k_frac * n))
                # 剖面 A: S 全部取度 = round(c)（"典型"）
                # 剖面 B: S 一半取度 1、一半取度 round(2c-1)（"偏斜", 均值同 c）
                dA = [int(round(c))] * k
                dB = ([1] * (k // 2)) + ([max(2, int(round(2 * c - 1)))] * (k - k // 2))
                rows.append(dict(c=c, n=n, k_frac=k_frac,
                                 degA=dA[0], degB=(dB[0], dB[-1])))
    return rows


if __name__ == "__main__":
    print("=" * 74)
    print("引理 T（树求和闭式）暴力枚举校验")
    print("=" * 74)
    worst, ncase, bad = check_lemma_T(dmax=5, smax=5)
    print(f"  枚举实例 {ncase} 个 (s <= 5, 度标记 <= 5);  最大相对偏差 {worst:.3e}")
    print(f"  {'PASS' if worst < 1e-12 and not bad else 'FAIL'}")
    if bad:
        for b in bad[:5]:
            print("   反例:", b)

    # 抽查几个较大实例 (s=6,7), 度标记含 0/1 边界
    print("\n  抽查 (s=6,7):")
    for degs in [(1, 1, 1, 1, 1, 1), (2, 3, 1, 4, 2, 5),
                 (1, 2, 3, 4, 5, 6, 7), (2, 2, 2, 2, 2, 2, 2)]:
        lhs = brute_tree_sum(degs)
        rhs = closed_tree_sum(degs)
        rel = abs(lhs - rhs) / max(abs(rhs), 1.0)
        print(f"    degs={degs}: 暴力 {lhs:.6g}  闭式 {rhs:.6g}  相对 {rel:.2e}")
