# -*- coding: utf-8 -*-
"""第十七轮 · R17-C: ER 系综 RS 局域稳定性 β_l(c) 重测（修正阻尼口径）。

## 为什么重测
第 8 轮旧脚本 `round8_er_stability.py`（已删）的 converge 用**逐指标线性混合**阻尼
（第 16 轮判定为 bug：种群塌缩为点质量，双副本判据下必然"稳定"）——
第 8/9 轮的 β_d(c) 表（c≤5 >14、c=8∈(8,14]、c=10∈(3,4]）全部作废。

## 协议（论文 FVS1RSBv07 §"Erdős–Rényi random graphs" 的双副本程序，
修正两处）
1. **收敛**：`cavity.popdyn_rs`（分布级阻尼 + 自适应加阻尼），到达
   无阻尼映射的真不动点分布（T[P]=P ⟺ (1-d)T[P]+dP=P）。
2. **关键滤波**：双副本探针**维持同一分布级阻尼 d**（且两副本共用同一
   随机数串：同一输入图、同一保留掩码）。对正特征值 μ>1（物理失稳模），
   (1-d)μ+d > 1 仍发散；翻转模（μ<0，迭代伪影，c≥6 在 β≈1–2 即骑环，
   而论文 β_l=β_d=β_c≫2）被阻尼抑制。于是事件判据只对**物理（RSB）模**
   敏感——这正是论文"先达稳态再扰动"程序在无阻尼无法达稳态时的正确实现。
3. **事件判据**（第 8 轮沿用）：d(t)>100·d(0) 判失稳、d(t)<1e-3·d(0)
   判稳定；绕开浮点地板。

## 论文对照（FVS1RSBv07 摘要）
ER 系综 β_d 与 β_c 在全部所探 c 不可区分（β_l 在小 c 与 β_d 重合，
c≥120 才分离）。故预测：β_l(c) ≈ β*(c)（R17-A 的熵危机点）。

用法: python research/statphys/rs_local_stability.py [--quick] [--cs 3,10]
"""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling import cavity as CV          # noqa: E402

OUT = _out("cavity", "rs_local_stability.json")

HI, LO = 100.0, 1e-3


def converge(c, beta, N, seed):
    """分布级阻尼收敛到真不动点。返回 (q0, qR, dkeep, e, ring_free)。"""
    r = CV.popdyn_rs(("er", c), beta, N=N, relax=500, meas=20, seed=seed,
                     adapt=True)
    return r["q0"], r["qR"], r["dkeep"], r["e"], bool(r["ring_free"])


def probe(c, beta, q0, qR, dkeep, eps=1e-3, seed=99, max_t=2000):
    """双副本探针：同一阻尼、同一随机数串；事件判据。"""
    cfg = CV._model_cfg(("er", c))
    rng = np.random.default_rng(seed)
    N = q0.size
    q0B = np.clip(q0 + eps * rng.standard_normal(N), 1e-12, 1.0)
    qRB = np.clip(qR + eps * rng.standard_normal(N) * (1.0 - q0B), 0.0, 1.0)
    d0 = float(np.mean(np.abs(q0 - q0B) + np.abs(qR - qRB)))
    d_last, verdict, t_ev = d0, "marginal", None
    for t in range(max_t):
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = CV._draw_inputs(rng, N, k)
        n0A, nRA = CV.bp_update(flat, k, starts, q0, qR, N, beta)
        n0B, nRB = CV.bp_update(flat, k, starts, q0B, qRB, N, beta)
        if dkeep > 0.0:
            keep = rng.random(N) < dkeep
            n0A = np.where(keep, q0, n0A)
            nRA = np.where(keep, qR, nRA)
            n0B = np.where(keep, q0B, n0B)
            nRB = np.where(keep, qRB, nRB)
        q0, qR, q0B, qRB = n0A, nRA, n0B, nRB
        d_last = float(np.mean(np.abs(q0 - q0B) + np.abs(qR - qRB)))
        if d_last > HI * d0:
            verdict, t_ev = "unstable", t + 1
            break
        if d_last < LO * d0:
            verdict, t_ev = "stable", t + 1
            break
    return dict(verdict=verdict, t_event=t_ev, d0=d0, d_last=d_last,
                ratio=d_last / d0 if d0 else float("nan"))


def job(args):
    c, beta, N = args
    q0, qR, dk, e, rf = converge(c, beta, N, seed=0)
    p = probe(c, beta, q0, qR, dk)
    return dict(c=c, beta=float(beta), dkeep=dk, e_conv=e, ring_free=rf, **p)


def main():
    quick = "--quick" in sys.argv
    cs = [1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]
    if "--cs" in sys.argv:
        i = sys.argv.index("--cs")
        cs = [float(x) for x in sys.argv[i + 1].split(",")]
    betas = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 13.0, 16.0,
             20.0, 24.0, 30.0]
    if quick:
        betas = [1.0, 4.0, 8.0, 13.0, 20.0]
    if "--betas" in sys.argv:
        i = sys.argv.index("--betas")
        betas = [float(x) for x in sys.argv[i + 1].split(",")]
    N = 65536

    jobs = [(c, b, N) for c in cs for b in betas]
    print("=" * 88)
    print("ER 的 RS 局域稳定性（分布级阻尼收敛 + 双副本同阻尼探针 + 事件判据）")
    with ProcessPoolExecutor(max_workers=8) as ex:
        rows = list(ex.map(job, jobs))

    res = {"N": N, "betas": betas, "cs": cs, "rows": rows}
    for c in cs:
        sub = [r for r in rows if r["c"] == c]
        print(f"--- c={c} ---")
        prev, bd = None, None
        for r in sub:
            flag = "" if r["ring_free"] else "  [阻尼后仍有残余环]"
            print(f"  β={r['beta']:5.1f}  {r['verdict']:>9s}  "
                  f"t={str(r['t_event']):>5s}  d: {r['d0']:.1e}→"
                  f"{r['d_last']:.1e} (×{r['ratio']:.1e})  "
                  f"damp={r['dkeep']:.2f}  e={r['e_conv']:.4f}{flag}")
            if r["verdict"] == "unstable" and bd is None:
                bd = r["beta"]
            if r["verdict"] == "stable":
                prev = r["beta"]
        msg = (f"  → β_l(c={c}) ∈ ({prev}, {bd}]" if bd
               else f"  → 网格内全部稳定（β_l > {betas[-1]}）")
        print(msg)
        res[f"beta_l_c{c}"] = dict(lo=prev, hi=bd)

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False, default=float)
    print(f"\n-> {OUT}")


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"total {time.time()-t0:.1f}s")
