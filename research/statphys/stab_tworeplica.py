# -*- coding: utf-8 -*-
"""第 7 轮 · RS 局域稳定性的双副本扰动检验（R7-C 的裁决实验）。

## 待裁决的问题
第 4/6 轮的 min-sum（零温 RS）种群动力学在 c ≳ 5.5 后给出 e_RS **非单调下降**
（c=12 时 0.246，而 φ/n 在标准耦合下必随 c 单调增），并在 c ≥ 6.5 处跌破
已证下界 ℓ(c)。两种解释：
  (a) 物理：RS 支在该处失稳（自旋玻璃转变），零温 RS 落到伪支；
  (b) 实现：min-sum 公式有缺陷。

(b) 已由两项证据排除：
  * 消息语义从 BP 权重直接重新导出（cost(0)=1, cost(R)=M, cost(l)=M−m_l 仅当
    γ_l>0）与实现 W=min(1,M,M−m*) 逐项一致；
  * 论文 FVS1RSBv07.tex 打印的 γ 方程 `M − min_l{min(ρ_l,η_l)−m_l}` 与其自身的
    η 方程 `η = γ−1+M+min_l{...}` **符号不自洽**：前者给出 M+m*（使 m* 失效），
    后者给出 M−m*。以 η 方程与 BP 权重为准，论文 γ 方程是**打印符号笔误**，
    我们的实现是正确的一侧。（见随机图去环数.md 第四篇 15 节）
  * 树上 min-sum 能量精确为 0、Bethe Z 与暴力枚举一致（已有验证）。

故只剩 (a)。本实验直接检验 (a)。

## 方法（论文 FVS1RSBv07.tex §"Erdős-Rényi random graphs" 明确规定的 ER 判据）
  "先跑种群动力学足够长时间达到稳态；然后把整个种群复制一份，轻微扰动其中
   一份；用**同一串随机数**继续迭代。若两个种群最终收敛到一起，称 BP 方程
   局域稳定，否则局域不稳定。"
（论文的解析判据 (K−1)λ²<1 只适用于 RR；ER 必须用上述数值程序。）

min-sum 版本同理：稳态后复制 + 扰动 + 同随机数演化，看扰动是否 shrink。

## 输出
  * min-sum (β=∞) 的 c 扫描：扰动增长/衰减率 → 定位 c_SG
  * 有限 β 的 (c, β) 网格：定位 β_d(c)

用法: python research/statphys/stab_tworeplica.py [mode=minsum|beta] [N=65536]
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import cavity as cv                 # noqa: E402
from decycling.paths import out as _out            # noqa: E402


def _minsum_pair_step(cfg, rng, gamA, rhoA, gamB, rhoB, N):
    """两个种群用**同一串随机数**各更新一步（min-sum）。"""
    k = cfg["kfun"](N, rng).astype(np.int64)
    flat, starts = cv._draw_inputs(rng, N, k)
    gA, rA, _ = cv.ms_update(flat, k, starts, gamA, rhoA, N)
    gB, rB, _ = cv.ms_update(flat, k, starts, gamB, rhoB, N)
    return gA, rA, gB, rB


def _bp_pair_step(cfg, rng, q0A, qRA, q0B, qRB, N, beta):
    """两个种群用同一串随机数各更新一步（有限 β BP）。"""
    k = cfg["kfun"](N, rng).astype(np.int64)
    flat, starts = cv._draw_inputs(rng, N, k)
    a0, aR = cv.bp_update(flat, k, starts, q0A, qRA, N, beta)
    b0, bR = cv.bp_update(flat, k, starts, q0B, qRB, N, beta)
    return a0, aR, b0, bR


def minsum_stability(c, N=65536, relax=600, probe=600, eps=1e-3, seed=0,
                     verbose=False):
    """min-sum 种群的局域稳定性。返回 (增长率, 轨迹)。

    增长率 γ_pert = ln(d(t2)/d(t1))/(t2−t1)，其中 d = 扰动的两倍范数。
    γ_pert < 0 → 稳定（扰动收缩）；> 0 → 不稳定。
    """
    rng = np.random.default_rng(seed)
    cfg = cv._model_cfg(("er", float(c)))
    gamA = rng.uniform(0.05, 0.95, N)
    rhoA = rng.uniform(0.0, 2.0, N)
    for _ in range(relax):
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = cv._draw_inputs(rng, N, k)
        gamA, rhoA, _ = cv.ms_update(flat, k, starts, gamA, rhoA, N)
    # 复制 + 扰动
    gamB = gamA * (1 + eps * rng.standard_normal(N))
    rhoB = rhoA + eps * rng.standard_normal(N)
    gamB = np.clip(gamB, 0.0, 10.0)
    rhoB = np.clip(rhoB, 0.0, 10.0)

    traj = []
    for t in range(probe):
        gamA, rhoA, gamB, rhoB = _minsum_pair_step(cfg, rng, gamA, rhoA,
                                                   gamB, rhoB, N)
        if (t + 1) % max(1, probe // 12) == 0:
            d = float(np.mean(np.abs(gamA - gamB) + np.abs(rhoA - rhoB)))
            traj.append((t + 1, d))
    ds = np.array([d for (_, d) in traj])
    # 用首尾做对数线性回归（避开初期瞬态）
    m = max(2, len(ds) // 2)
    tt = np.array([t for (t, _) in traj], dtype=float)[m - 1:]
    yy = np.log(np.maximum(ds[m - 1:], 1e-300))
    if len(tt) >= 2:
        rate = float(np.polyfit(tt, yy, 1)[0])
    else:
        rate = float("nan")
    return rate, traj


def beta_stability(c, beta, N=65536, relax=600, probe=400, eps=1e-4, seed=0):
    """有限 β 的局域稳定性（同一协议）。返回增长率。"""
    rng = np.random.default_rng(seed)
    cfg = cv._model_cfg(("er", float(c)))
    q0A = rng.uniform(0.2, 0.8, N)
    qRA = rng.uniform(0.0, 0.5, N) * (1.0 - q0A)
    for _ in range(relax):
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = cv._draw_inputs(rng, N, k)
        q0A, qRA = cv.bp_update(flat, k, starts, q0A, qRA, N, beta)
    q0B = np.clip(q0A + eps * rng.standard_normal(N), 1e-12, 1.0)
    qRB = np.clip(qRA + eps * rng.standard_normal(N) * (1 - q0B), 0.0, 1.0)
    ds = []
    for t in range(probe):
        q0A, qRA, q0B, qRB = _bp_pair_step(cfg, rng, q0A, qRA, q0B, qRB, N,
                                           beta)
        if (t + 1) % max(1, probe // 12) == 0:
            ds.append(float(np.mean(np.abs(q0A - q0B) + np.abs(qRA - qRB))))
    ds = np.array(ds)
    tt = np.arange(1, len(ds) + 1, dtype=float)
    m = max(2, len(ds) // 2)
    if len(ds) - m + 1 >= 2:
        rate = float(np.polyfit(tt[m - 1:], np.log(np.maximum(ds[m - 1:],
                                                              1e-300)), 1)[0])
    else:
        rate = float("nan")
    return rate, list(zip(tt.tolist(), ds.tolist()))


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    mode = args.get("mode", "minsum")
    N = int(float(args.get("N", 65536)))
    out = {}

    if mode in ("minsum", "both"):
        CS = (1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.25, 5.5, 5.75,
              6.0, 7.0, 8.0, 10.0)
        print("== min-sum (β=∞) 的局域稳定性：扰动增长率 γ_pert ==")
        print("   γ_pert < 0 → 扰动收缩（RS 局域稳定）; > 0 → 失稳")
        print(f"{'c':>6} {'γ_pert':>10} {'d(首)':>10} {'d(末)':>10}  判别")
        rows = []
        for c in CS:
            t0 = time.time()
            rate, traj = minsum_stability(c, N=N, seed=0)
            d0, d1 = traj[0][1], traj[-1][1]
            v = "稳定" if rate < 0 else "**失稳**"
            rows.append(dict(c=c, rate=rate, d_first=d0, d_last=d1,
                             verdict=v))
            print(f"{c:6.2f} {rate:+10.5f} {d0:10.2e} {d1:10.2e}  {v}"
                  f"   ({time.time()-t0:.0f}s)", flush=True)
        out["minsum"] = rows
        # 找 c_SG: 最后一个稳定点 / 第一个失稳点
        first_unstable = next((r["c"] for r in rows if r["rate"] >= 0), None)
        last_stable = next((r["c"] for r in reversed(rows) if r["rate"] < 0),
                           None)
        print(f"\n  → c_SG ∈ ({last_stable}, {first_unstable}]"
              if first_unstable else "\n  → 全部稳定")

    if mode in ("beta", "both"):
        print("\n== 有限 β 的局域稳定性：β_d(c) 的定位 ==")
        grid = {}
        for c in (3.0, 5.0, 8.0, 10.0):
            for beta in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0):
                rate, _ = beta_stability(c, beta, N=N, seed=0)
                grid[f"c{c}_b{beta}"] = rate
                print(f"  c={c:5.1f} β={beta:4.1f}  γ_pert={rate:+9.5f}  "
                      f"{'稳定' if rate < 0 else '**失稳**'}", flush=True)
            bd = None
            prev = None
            for beta in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0):
                r = grid[f"c{c}_b{beta}"]
                if r >= 0:
                    bd = beta
                    break
                prev = beta
            print(f"  → c={c}: β_d ∈ ({prev}, {bd}]")
        out["beta"] = grid

    path = _out("cavity", "rs_stability_rr.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(f"\nsaved: {path}")


if __name__ == "__main__":
    main()
