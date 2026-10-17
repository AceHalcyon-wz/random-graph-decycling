# -*- coding: utf-8 -*-
"""第 7 轮 · 有限 β 种群动力学的收敛性探针（R7-A 的诊断分支）。

> **⚠ 已弃用（同轮内被取代），保留仅作失败路径留档。**
> 本文件的 `frozen_beta_deriv` 有缺陷：它为每个 β **重新抽取随机数**
> （`dv` / `flat` / `starts` 在循环内重抽），于是三个 β 的 Φ 各有独立的
> MC 噪声 σ ≈ sd(ln z_i)/√M ≈ 3e-3；再除以 2h（h=1e-3）放大 500 倍，
> 伪造出 "−∂Φ/∂β|冻结 = 8.02 而 e = 0.774" 这种假的不一致。
> **驻定性其实成立**（误差随 h² → 0），正确实现见
> `research/statphys/stab_stationarity.py`（三个 β 共用同一组随机数，h 取 0.5/0.2/0.05
> 三档，误差按 O(h²) 收敛到 0）。
> 收敛轨迹部分（T2）仍有效，但同样推荐用 stab_stationarity 的版本。


## 待解释的矛盾
用**精确**能量估计器 e(β)=⟨q0_i⟩ 重扫 c=10 后：
  * e(β) 单调下降 0.674 → 0.428，处处 ≥ ℓ(10)=0.4005（第 6 轮的"证伪"是
    有限差分假象 —— 已确认）；
  * 但 s = Φ + βe 却从 0.56 **升到** 2.74。热力学恒等式
        ds/dβ = β·de/dβ ≤ 0   (因为 e 随 β 递减)
    要求 s 单调下降。s 上升 ⟹ Φ 与 e 不自洽。

## 候选原因
  (i) 种群未收敛：relax=200 个 sweep 在大 β 处不够，Φ 仍在漂移；
  (ii) Φ 的测量有重尾：ln z_i 的方差在大 β 处为 O(β²)，样本均值收敛慢；
  (iii) 退火把种群锁在亚稳支上（每个 β 从上一个 β 的消息出发）；
  (iv) Bethe 自由能公式本身在 ER 上不成立（树上已验证，可能性最低）。

## 本探针的判别设计
对固定的 (c, β)，交叉比较 relax ∈ {200, 1000, 4000} × {冷启动, 退火启动}，
并额外报告：
  * Φ 在最后 25% sweep 上的漂移量（收敛的直接证据）；
  * ln z_i 在种群中的标准差（重尾/方差诊断）；
  * **驻定性检验**：把收敛后的消息冻结，只改 β（β±h），看 Φ 的偏导数
    −∂Φ/∂β|msgs 是否等于 e。这是恒等式 ds/dβ=β de/dβ 的充分条件，
    与 (i)-(iv) 无关，必然成立；若它都不成立则是实现错误。

用法: python research/statphys/stab_conv_probe.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import cavity as cv                 # noqa: E402


def frozen_beta_deriv(cfg, q0, qR, beta, h=1e-3, M=200000, seed=7):
    """冻结消息，只变 β：返回 (−∂Φ/∂β|msgs, e(β)) 与 ln z_i 的标准差。"""
    rng = np.random.default_rng(seed)
    N = q0.size
    out = {}
    for b in (beta - h, beta, beta + h):
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = cv._draw_inputs(rng, N, dv)
        w0, wR, wX = cv._bp_terms(flat, dv, starts, q0, qR, M, b)
        z = np.maximum(w0 + wR + wX, 1e-300)
        i1 = rng.integers(0, N, M)
        i2 = rng.integers(0, N, M)
        lzi = np.log(z)
        lzij = cv.bp_edge_measure(q0[i1], qR[i1], q0[i2], qR[i2])
        out[b] = (float(lzi.mean()) - cfg["edgefac"] * float(lzij.mean()),
                  float((w0 / z).mean()), float(lzi.std()))
    phim, em, sdm = out[beta - h]
    _, e0, sd0 = out[beta]
    phip, ep, sdp = out[beta + h]
    return (-(phip - phim) / (2 * h), 0.5 * (em + ep), e0, sd0)


def probe(c, beta, relax, init, N=49152, meas=60, seed=0, tag=""):
    rng = np.random.default_rng(seed)
    cfg = cv._model_cfg(("er", float(c)))
    if init is None:
        q0 = rng.uniform(0.2, 0.8, N)
        qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
    else:
        q0, qR = init[0].copy(), init[1].copy()

    def sweep():
        nonlocal q0, qR
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = cv._draw_inputs(rng, N, k)
        q0, qR = cv.bp_update(flat, k, starts, q0, qR, N, beta)

    for _ in range(relax):
        sweep()
    # 漂移：再跑 relax//4 步，记录 Φ 的变化
    def measure():
        M = 200000
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = cv._draw_inputs(rng, N, dv)
        w0, wR, wX = cv._bp_terms(flat, dv, starts, q0, qR, M, beta)
        z = np.maximum(w0 + wR + wX, 1e-300)
        i1 = rng.integers(0, N, M)
        i2 = rng.integers(0, N, M)
        phi = (float(np.log(z).mean())
               - cfg["edgefac"] * float(cv.bp_edge_measure(
                   q0[i1], qR[i1], q0[i2], qR[i2]).mean()))
        return phi, float((w0 / z).mean())

    phi0, e0 = measure()
    for _ in range(max(1, relax // 4)):
        sweep()
    phi1, e1 = measure()
    dphi, de = phi1 - phi0, e1 - e0
    fp, epm, e_exact, sd = frozen_beta_deriv(cfg, q0, qR, beta)
    s = phi1 + beta * e1
    print(f"  {tag:>10s} relax={relax:5d}  Φ={phi1:+9.5f}  e={e1:.5f}  "
          f"s={s:+8.4f}  |  漂移 Φ={dphi:+7.4f} e={de:+7.4f}  |  "
          f"−∂Φ/∂β|冻结={fp:.5f} vs e={e_exact:.5f} (差 {fp - e_exact:+.2e})  "
          f"sd(ln z_i)={sd:.2f}")
    return dict(phi=phi1, e=e1, s=s, drift_phi=dphi, drift_e=de,
                frozen_dphidb=fp, e_frozen=e_exact, sd_lnzi=sd,
                relax=relax, cold=(init is None))


def main():
    c = 10.0
    N = 49152
    print(f"== c={c}, N={N} 的收敛性探针 ==")
    results = []
    for beta in (6.0, 12.0):
        print(f"\n--- β={beta} ---")
        init = None
        # 冷启动基准：从随机初值跑到 relax=4000
        r = probe(c, beta, 4000, None, N=N, tag="cold/4000")
        results.append(("cold4000", beta, r))
        cold = None
        # 冷启动 + 短 relax（检验 relax 是否不够）
        for relax in (200, 1000):
            rr = probe(c, beta, relax, None, N=N, tag=f"cold/{relax}")
            results.append((f"cold{relax}", beta, rr))
        # 退火：从 β−2 的收敛态出发
        bprev = beta - 2.0
        rng = np.random.default_rng(0)
        cfg = cv._model_cfg(("er", float(c)))
        q0 = rng.uniform(0.2, 0.8, N)
        qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
        for b in (bprev,):
            for _ in range(1000):
                k = cfg["kfun"](N, rng).astype(np.int64)
                flat, starts = cv._draw_inputs(rng, N, k)
                q0, qR = cv.bp_update(flat, k, starts, q0, qR, N, b)
        for relax in (200, 1000):
            rr = probe(c, beta, relax, (q0, qR), N=N, tag=f"anneal/{relax}")
            results.append((f"anneal{relax}", beta, rr))
    print("\n结论提示: 若 'cold/200' 与 'cold/4000' 的 Φ 差异远大于漂移量, "
          "则 (i) 种群未收敛为主要原因; 若 −∂Φ/∂β|冻结 == e 恒成立但 s 仍上升, "
          "则 (ii) Φ 的测量/重尾为主要原因。")


if __name__ == "__main__":
    main()
