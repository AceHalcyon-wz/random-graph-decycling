# -*- coding: utf-8 -*-
"""第十五轮 · R15-B: 淬火二阶矩探针 (F2/P1b 方向的决定性实验).

## 问题
第 11 轮证明朴素 (退火) 二阶矩在 α_2m⁰(c) 处被近恒同对压垮 (OGP 型聚类).
第 14 轮定理 G 把一阶矩条件化到典型剖面 (α_d). 开放问题:
**淬火**二阶矩 —— 固定典型剖面 d_typ 上 E[X²|d]/E[X|d]² —— 是否也在
α_d 之下指数发散?

* 若淬火比值 = e^{o(n)} (至 α_d−ε): 二阶矩法在典型剖面成立, 配合定理 G
  即得 **P1b (ρ = 1−α_d)** —— 课题核心突破的直接入口.
* 若仍 e^{κn} (κ>0) 发散: 聚类是图内现象, 必须走 DSS 型重叠条件化.

## 方法
对每个 (c, α, n): 取 d_typ (Poisson(c) 典型剖面, Round 13 的
typical_profile), 蒙特卡洛采样 M 个 CM(d_typ) 均匀配对 (多重图口径,
与定理 G 的框架一致); 逐图**精确**计数 X_k = # size-k 无圈诱导子图
(bitset 向量化预筛 + 剥叶精确判), 得:
  (i)  E[X|d] 的 MC 估计 (n<=18 时与 Round 13 精确值对照校准);
  (ii) 比值 R = E[X²|d]/E[X|d]² 与 ln R / n 的 n-趋势;
  (iii) 解对重叠分布 (聚类的直接显影), 对照第 11 轮的 ν*.
退火参照: κ_ann(α,c) = max_ν R₀(ν;α,c) (第 11 轮闭式, Jensen 下界).

用法: python research/secondmoment/quench_probe.py [--quick]
"""
import importlib.util
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import secondmoment as SM   # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "r13deg", os.path.join(ROOT, "research", "bounds",
                        "firstmoment_degcond_probe.py"))
R13 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R13)

ALPHA_D = {3.0: 0.87006, 8.0: 0.60028}      # 第 14 轮终表
ALPHA_2M0 = {3.0: 0.8301, 8.0: 0.6048}      # 第 11 轮退火失效边界


# ----------------------------------------------------------------------------
# 基础机器
# ----------------------------------------------------------------------------

def masks_for(n, k):
    """全部 C(n,k) 个 size-k 子集的位掩码数组 (int64, 一次性预计算)."""
    from itertools import combinations
    out = np.empty(0, dtype=np.int64)
    masks = []
    for comb in combinations(range(n), k):
        m = 0
        for v in comb:
            m |= 1 << v
        masks.append(m)
    return np.array(masks, dtype=np.int64)


def graph_from_pairing(d, rng):
    """CM(d) 均匀配对 -> (adj, bad) 位掩码.

    adj[v]: 简单邻接 (去重); bad[v]: w 的掩码, 其中多重边 (u,w) 的 w
    或自环 (v,v) 的 v —— 这些是"坏端点": 若 v,w ∈ S 则 S 内有环.
    """
    n = len(d)
    stubs = np.repeat(np.arange(n), np.asarray(d, dtype=int))
    perm = rng.permutation(len(stubs))
    u = stubs[perm[0::2]]
    w = stubs[perm[1::2]]
    adj = [0] * n
    bad = [0] * n
    seen = set()
    for a, b in zip(u.tolist(), w.tolist()):
        adj[a] |= 1 << b
        adj[b] |= 1 << a
        key = (a, b) if a < b else (b, a)
        if a == b:
            bad[a] |= 1 << a          # 自环
        elif key in seen:
            bad[a] |= 1 << b          # 二重边 (及以上)
            bad[b] |= 1 << a
        else:
            seen.add(key)
    return adj, bad


def is_acyclic(S, adj, k):
    """剥叶判 S (位掩码) 的诱导子图 (简单部分) 是否森林. |S| = k."""
    SS = S
    remaining = k
    while remaining > 0:
        found = False
        T = SS
        while T:
            v = (T & -T).bit_length() - 1
            T &= T - 1
            if (adj[v] & SS).bit_count() <= 1:
                SS &= ~(1 << v)
                remaining -= 1
                found = True
        if not found:
            return False
    return True


def count_forests(masks, k, n, adj, bad):
    """位运算预筛 + 剥叶精确判. 返回 (X, 森林掩码列表)."""
    if len(masks) == 0:
        return 0, []
    e = np.zeros(len(masks), dtype=np.int32)
    badhit = np.zeros(len(masks), dtype=bool)
    any_in = np.zeros(len(masks), dtype=bool)
    for v in range(n):
        av, bv = adj[v], bad[v]
        if av == 0 and bv == 0:
            continue
        inS = ((masks >> v) & 1).astype(bool)
        any_in |= inS
        if av:
            e += np.where(inS, np.bitwise_count(np.bitwise_and(av, masks)),
                          0).astype(np.int32)
        if bv:
            badhit |= inS & (np.bitwise_and(bv, masks) != 0)
    ok = (~badhit) & any_in & (e // 2 <= k - 1)
    surv = masks[ok].tolist()
    forests = [S for S in surv if is_acyclic(S, adj, k)]
    return len(forests), forests


# ----------------------------------------------------------------------------
# 主探针
# ----------------------------------------------------------------------------

def run_config(c, alpha, n, M, seed=0, n_pairs_overlap=50):
    k = int(round(alpha * n))
    if k < 2 or k > n:
        return None
    d = R13.typical_profile(n, c)
    two_m = sum(d)
    if two_m % 2:
        return None
    masks = masks_for(n, k)
    rng = np.random.default_rng(seed)
    Xs = []
    overlaps = []
    t0 = time.time()
    for _ in range(M):
        adj, bad = graph_from_pairing(d, rng)
        X, forests = count_forests(masks, k, n, adj, bad)
        Xs.append(X)
        if len(forests) >= 2:
            F = np.array(forests, dtype=np.int64)
            for _ in range(n_pairs_overlap):
                i, j = rng.integers(0, len(F), 2)
                overlaps.append(int((int(F[i]) & int(F[j])).bit_count()))
    Xs = np.array(Xs, dtype=float)
    m1 = float(Xs.mean())
    m2 = float((Xs ** 2).mean())
    ratio = m2 / m1 ** 2 if m1 > 0 else float("inf")
    # 重叠直方图 (条件于 X>=2)
    if overlaps:
        ov = np.array(overlaps, dtype=float)
        ov_summary = dict(mean=float(ov.mean()), mode=float(np.bincount(
            ov.astype(int)).argmax()), frac_ge_09=0.0)
        ov_summary["frac_ge_09"] = float((ov / k >= 0.9).mean())
    else:
        ov_summary = None
    # 精确校准 (n 小时)
    exact = None
    if n <= 18:
        try:
            Q, _ = R13.E_X_quenched(d, n, k)
            exact = float(Q)
        except Exception:
            exact = None
    kappa_ann = SM.max_R0(k / n, c)[0]
    return dict(c=c, alpha=alpha, alpha_eff=k / n, n=n, k=k, M=M,
                mean_X=m1, se_mean_X=float(Xs.std() / np.sqrt(M)),
                exact_X=exact, p_positive=float((Xs > 0).mean()),
                mean_X2=m2, ratio=ratio,
                ln_ratio_over_n=float(np.log(ratio) / n) if ratio > 0
                and np.isfinite(ratio) and ratio > 0 else None,
                kappa_ann=kappa_ann, overlap=ov_summary,
                secs=round(time.time() - t0, 1))


def main():
    quick = "--quick" in sys.argv
    configs = []
    # c=3: 决定性区间 (α_2m⁰, α_d) = (0.830, 0.870); 0.80 为对照 (< α_2m⁰)
    for a in (0.80, 0.84, 0.855, 0.865):
        for n in (20, 24, 28, 32):
            M = 2000 if n <= 24 else 1200
            configs.append((3.0, a, n, M))
    # c=8: P1b-梦场景 (α_2m⁰ = 0.6048 > α_d = 0.6003)
    for a in (0.55, 0.58, 0.592):
        for n in (20, 24):
            M = 1500 if n == 20 else 400
            configs.append((8.0, a, n, M))
    if quick:
        configs = configs[:2]
    rows = []
    out_path = _out("secondmoment", "quench_probe.json")
    print(f"{'c':>4} {'α':>6} {'n':>3} {'k':>3} {'E[X]':>9} {'精确':>9} "
          f"{'P(X>0)':>7} {'ratio':>9} {'lnR/n':>7} {'κ_ann':>7} "
          f"{'ν̄/k':>6} {'≥0.9':>5} {'s':>6}")
    for c, a, n, M in configs:
        r = run_config(c, a, n, M, seed=int(c * 100 + a * 1000 + n))
        if r is None:
            continue
        rows.append(r)
        ex = "%.3g" % r["exact_X"] if r["exact_X"] is not None else "—"
        lnr = "%.4f" % r["ln_ratio_over_n"] if r["ln_ratio_over_n"] is not None else "—"
        ov = r["overlap"]
        ovmean = "%.3f" % (ov["mean"] / r["k"]) if ov else "—"
        ov9 = "%.2f" % ov["frac_ge_09"] if ov else "—"
        print(f"{c:>4} {a:>6} {n:>3} {r['k']:>3} {r['mean_X']:>9.3g} "
              f"{ex:>9} {r['p_positive']:>7.3f} {r['ratio']:>9.3g} "
              f"{lnr:>7} {r['kappa_ann']:>7.4f} {ovmean:>6} {ov9:>5} "
              f"{r['secs']:>6}")
        json.dump(rows, open(out_path, "w", encoding="utf-8"), indent=1,
                  ensure_ascii=False, default=float)
    print(f"\n-> {out_path}")


if __name__ == "__main__":
    main()
