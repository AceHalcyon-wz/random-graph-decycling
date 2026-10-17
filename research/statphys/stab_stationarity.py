# -*- coding: utf-8 -*-
"""第 7 轮 · 冻结消息的驻定性检验 + 种群收敛轨迹（R7-A 的裁决分支）。

## 背景
用精确估计器 e(β)=⟨q0_i⟩ 重扫 c=10 后，e(β) 处处 ≥ ℓ(c)（第 6 轮的
"RS 支被证伪"确认为有限差分假象），**但 s = Φ + βe 随 β 上升**，违反恒等式
    ds/dβ = β·de/dβ ≤ 0 .
Φ 与 e 必有一个不可靠。

## 本脚本的两项检验
**T1 驻定性（与收敛性无关，必成立）。** 把收敛后的消息**冻结**，只让 β 变：
此时只有 w(0)=e^{−β} 变化，故
    −∂Φ/∂β|_{msgs frozen} = ⟨q0_i⟩ = e
必须**逐位成立**。
  实现要点（第 7 轮踩过的坑）：三个 β 必须用**同一组随机数**（同一 dv /
  同一 flat / 同一 i1,i2），否则 MC 噪声被 1/(2h) 放大到 O(1)，会伪造出
  8.0 vs 0.77 这种"不一致"。h 也不能太小：取 h ∈ {0.5, 0.2, 0.05}，
  若三者一致到 1e-6，则既无离散误差也无噪声放大。

**T2 收敛轨迹。** 冷启动后逐段记录 (Φ, e)，看 e(t) 是否真的稳定，
以及不同 relax 是否给出同一答案（此前冷启动 4000 步与退火 200 步给出
e = 0.774 vs 0.015，差距过大，不能归结为统计噪声）。

用法: python research/statphys/stab_stationarity.py [relax=1500]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import cavity as cv                 # noqa: E402


def run_pop(c, beta, N, relax, seed=0, init=None, trace_every=None):
    """冷/热启动跑种群动力学。返回 (q0, qR, trace)。"""
    rng = np.random.default_rng(seed)
    cfg = cv._model_cfg(("er", float(c)))
    if init is None:
        q0 = rng.uniform(0.2, 0.8, N)
        qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
    else:
        q0, qR = init[0].copy(), init[1].copy()
    trace = []
    for t in range(relax):
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = cv._draw_inputs(rng, N, k)
        q0, qR = cv.bp_update(flat, k, starts, q0, qR, N, beta)
        if trace_every and (t + 1) % trace_every == 0:
            dv = cfg["dfun"](200000, rng).astype(np.int64)
            f2, s2 = cv._draw_inputs(rng, N, dv)
            w0, wR, wX = cv._bp_terms(f2, dv, s2, q0, qR, 200000, beta)
            z = np.maximum(w0 + wR + wX, 1e-300)
            i1 = rng.integers(0, N, 200000)
            i2 = rng.integers(0, N, 200000)
            phi = (float(np.log(z).mean()) - cfg["edgefac"] * float(
                cv.bp_edge_measure(q0[i1], qR[i1], q0[i2], qR[i2]).mean()))
            trace.append((t + 1, phi, float((w0 / z).mean())))
    return q0, qR, cfg, trace


def stationarity(cfg, q0, qR, beta, M=400000, seed=7, hs=(0.5, 0.2, 0.05)):
    """T1: 冻结消息后只变 β。返回 (Φ, e, [(h, −∂Φ/∂β|冻结, e)])。"""
    rng = np.random.default_rng(seed)
    N = q0.size
    dv = cfg["dfun"](M, rng).astype(np.int64)
    flat, starts = cv._draw_inputs(rng, N, dv)
    i1 = rng.integers(0, N, M)
    i2 = rng.integers(0, N, M)
    lzij = float(cv.bp_edge_measure(q0[i1], qR[i1], q0[i2], qR[i2]).mean())

    def phi_e(b):
        w0, wR, wX = cv._bp_terms(flat, dv, starts, q0, qR, M, b)
        z = np.maximum(w0 + wR + wX, 1e-300)
        return (float(np.log(z).mean()) - cfg["edgefac"] * lzij,
                float((w0 / z).mean()))

    p0, e0 = phi_e(beta)
    rows = []
    for h in hs:
        pp, _ = phi_e(beta + h)
        pm, _ = phi_e(beta - h)
        rows.append((float(h), -(pp - pm) / (2 * h), e0))
    return p0, e0, rows


def main():
    args = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    relax = int(float(args.get("relax", 1500)))
    N = 49152
    cases = [(3.0, 2.0), (3.0, 8.0), (10.0, 2.0), (10.0, 6.0)]
    print("== T1 驻定性: −∂Φ/∂β|冻结 应逐位等于 e = ⟨q0_i⟩ ==")
    print("   (三个 β 共用同一组随机数; h 三重网格用于分离离散误差与噪声)")
    for c, beta in cases:
        q0, qR, cfg, _ = run_pop(c, beta, N, relax, seed=0)
        p0, e0, rows = stationarity(cfg, q0, qR, beta)
        errs = [abs(fd - e) for (_, fd, e) in rows]
        print(f"\nc={c:5.1f} β={beta:4.1f}  (relax={relax})   Φ={p0:+.6f} e={e0:.6f}")
        for h, fd, e in rows:
            print(f"   h={h:4.2f}  −∂Φ/∂β|冻结={fd:.8f}  e={e:.8f}  |差|={abs(fd-e):.2e}")
        print(f"   → 驻定性 {'成立' if max(errs) < 1e-5 else '**不成立**'}"
              f" (最大差 {max(errs):.2e})")

    print("\n\n== T2 收敛轨迹: 冷启动后 e(t) 是否稳定 ==")
    for c, beta in ((3.0, 8.0), (10.0, 6.0)):
        q0, qR, cfg, trace = run_pop(c, beta, N, relax, seed=0,
                                     trace_every=max(1, relax // 10))
        print(f"\nc={c:5.1f} β={beta:4.1f}")
        for t, phi, e in trace:
            print(f"   t={t:6d}  Φ={phi:+9.5f}  e={e:.6f}  s={phi + beta*e:+8.4f}")


if __name__ == "__main__":
    main()
