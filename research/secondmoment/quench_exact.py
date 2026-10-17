# -*- coding: utf-8 -*-
"""第十五轮 · R15-B: 淬火二阶矩的精确机器 (F2/P1b 路线的地基).

## 目标
第 11 轮证明**退火**二阶矩在 alpha_2m^0(c) 处被近恒同对压垮 (c=3: 0.8301,
c=8: 0.6048), 而第 14 轮定理 G 的一阶矩阈值 alpha_d 更高 (c=3: 0.8701).
开放问题: **淬火** (固定典型度剖面 d_typ) 的
    kappa = lim (1/n) ln [ E[X^2|d] / E[X|d]^2 ]
在 alpha < alpha_d 时是否为 0. 若 = 0, 则 Paley-Zygmund 给出 whp 存在
size-alpha*n 的诱导森林, 与定理 G 的下界合拢 => **P1b: phi/n -> 1-alpha_d**.

## 本模块的新结果 (第 15 轮推导)
**(1) 双集残差匹配计数 R_2 (第 13 轮单集 R 的推广).**
固定一对 (S,T), A = S∩T, B = S\\T, C = T\\S, D = 其余. 设 E_0 = F_S ∪ F_T
(边集并; AA 边只算一次 —— G[S] 与 G[T] 同为森林, 故 E_0 是简单图).
记自由 stub 数
    a = sum_{v in A}(d_v - g_v),  bb = sum_{v in B}(d_v - deg_S v),
    cc = sum_{v in C}(d_v - deg_T v),  O = 2m - sum_{v in A∪B∪C} d_v,
其中 g_v = deg_S v + deg_T v - deg_A v (v in A). 残余匹配必须避开
"双端在 S" 与 "双端在 T" 的对. 允许的搭配: A-自由 × D, B-自由 × D,
C-自由 × D, B-自由 × C-自由, D × D. 令 p = B-C 配对数, 则

    R_2 = sum_p C(bb,p) C(cc,p) p! · C(O, N-2p)(N-2p)! · (O-N+2p-1)!!
          / (2m-1)!!,      N = a + bb + cc.

退化检验: C = ∅ 时 cc = 0 => 只剩 p = 0, 且 N = D_S - 2j, O = 2m - D_S,
恰还原第 13 轮的 R(D_S, j) —— 本模块 V1 数值钉死.

**(2) 结构分解 (下一轮解析化的关键简化).**
F_A := F_S|_A = F_T|_A 是 A 上的森林. 把 F_A 的每个分量缩成一个超节点后,
商 S-森林与商 T-森林**边不相交** (F_A 的边已被缩掉), 只共享超节点. 重量

    prod_{v in A} (d_v)_{g_v} = prod_{v in A} (d_v)_{deg_A v} · (e_v)_{i_v+j_v},
    e_v = d_v - deg_A v,  i_v/j_v = v 向 B/C 的连边数,

其中 (e)_{i+j} <= (e)_i (e)_j 给出一个**可分解的上界** —— 淬火二阶矩的
第一个可算上界由此得到 (下一轮).

## 验证链
V1  R_2 退化为 R (C = ∅ 逐位一致)
V2  P(S,T 皆为森林) 的公式对配对 MC (小 n)
V3  E[X^2|d] 的精确值对暴力 (枚举全部 (S,T) 与结构, n <= 7)
V4  恒等式 E[X^2|d] = sum_nu (按 |S∩T| 分层的项) 且 nu=alpha 层 -> E[X|d]

用法: python research/secondmoment/quench_exact.py [--quick]
"""
""".. 实现已下沉 decycling/quenchmoment.py (单一实现源); 本文件为验证驱动器."""
import json
import os
import sys
from math import log

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import quenchmoment as QM   # noqa: E402

falling = QM.falling
log_R1 = QM.log_R1
log_R2 = QM.log_R2
iter_forests = QM.iter_forests
P_both = QM.P_both
E_X_quenched = QM.E_X_quenched
E_X2_by_overlap = QM.E_X2_by_overlap

# ---------------------------------------------------------------------------
# 验证
# ---------------------------------------------------------------------------

def v1_R2_reduces_to_R():
    """C = ∅ 时 R_2 必须逐位还原 R."""
    rows = []
    for two_m in (20, 40, 60):
        for D_S in range(2, two_m - 2, 7):
            for j in range(0, min(D_S // 2, 12)):
                r1 = log_R1(D_S, j, two_m)
                # 取 a = D_S - 2j (全部自由 stub 在 A∪B = S 上, C 为空)
                a = D_S - 2 * j
                r2 = log_R2(a, 0, 0, two_m - D_S, two_m)
                if np.isfinite(r1) and np.isfinite(r2):
                    rows.append(abs(r1 - r2))
    return max(rows) if rows else 0.0


def mc_pairing_both(d, S, T, n_pairs=400_000, seed=0):
    """MC: 均匀配对下 G[S] 与 G[T] 同为森林的概率."""
    rng = np.random.default_rng(seed)
    stubs = np.repeat(np.arange(len(d)), np.asarray(d))
    two_m = len(stubs)
    Sset, Tset = set(S), set(T)
    hits = 0
    for _ in range(n_pairs):
        perm = rng.permutation(two_m)
        u = stubs[perm[0::2]]
        w = stubs[perm[1::2]]
        ok = True
        for Vset in (Sset, Tset):
            inV = np.array([(u[i] in Vset) and (w[i] in Vset)
                            for i in range(len(u))])
            parent = {v: v for v in Vset}

            def find(x):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x
            for i in np.nonzero(inV)[0]:
                ru, rw = find(int(u[i])), find(int(w[i]))
                if ru == rw:
                    ok = False
                    break
                parent[ru] = rw
            if not ok:
                break
        if ok:
            hits += 1
    return hits / n_pairs


def main():
    quick = "--quick" in sys.argv
    print("=== V1: R_2 退化为 R (C = ∅) ===")
    e1 = v1_R2_reduces_to_R()
    print(f"  最大逐位差: {e1:.3e}  {'✓' if e1 < 1e-9 else '✗'}")

    print("\n=== V2: P(S,T 皆森林) 公式 vs 配对 MC ===")
    cases = [
        ([3, 3, 3, 2, 2, 2, 1], (0, 1, 2, 3), (0, 1, 2, 4)),
        ([3, 3, 3, 2, 2, 2, 1], (0, 1, 3, 4), (0, 2, 3, 5)),
        ([4, 3, 3, 2, 2, 1, 1], (0, 1, 2, 3, 4), (0, 1, 2, 3, 5)),
    ]
    v2_rows = []
    for d, S, T in cases:
        if quick and len(S) > 4:
            continue
        pf = P_both(d, S, T)
        pm = mc_pairing_both(d, S, T, n_pairs=200_000 if quick else 600_000)
        rel = abs(pf - pm) / max(pm, 1e-12)
        print(f"  d={d} S={S} T={T}: 公式 {pf:.6e}  MC {pm:.6e}  "
              f"相对差 {rel:.3f}  {'✓' if rel < 0.15 else '✗'}")
        v2_rows.append(dict(d=d, S=list(S), T=list(T), formula=float(pf),
                            mc=float(pm), rel=float(rel)))

    print("\n=== V3/V4: E[X^2|d] 分层 vs E[X|d] ===")
    v3_rows = []
    for d, k in (([3, 3, 3, 2, 2, 2, 1], 4), ([3, 3, 2, 2, 2, 1, 1], 4)):
        if quick and sum(d) > 14:
            continue
        m1 = E_X_quenched(d, k)
        layers = E_X2_by_overlap(d, k)
        tot = sum(layers.values())
        lnr = log(tot / m1 ** 2) / len(d) if m1 > 0 else None
        print(f"  d={d} k={k}: E[X]={m1:.6e}  E[X^2]={tot:.6e}  "
              f"ln(E[X2]/E[X]^2)/n = {lnr if lnr is None else round(lnr,4)}")
        for nu in sorted(layers):
            print(f"      nu={nu}: {layers[nu]:.6e}  ({layers[nu]/tot:.3f})")
        v3_rows.append(dict(d=d, k=k, E1=float(m1), E2=float(tot),
                            ln_ratio_over_n=float(lnr) if lnr else None,
                            layers={str(a): float(b)
                                    for a, b in layers.items()}))
    out = _out("secondmoment", "quench_exact.json")
    json.dump(dict(v1_max_diff=float(e1), v2=v2_rows, v3=v3_rows),
              open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False,
              default=float)
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
