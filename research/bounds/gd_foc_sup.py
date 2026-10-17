# -*- coding: utf-8 -*-
"""第 21 轮 · R21-A: g_d 上确界的 FOC 一致族求解器 (裁决第 15 轮"边界 sup").

## 背景: 三次"边界"误判的连锁
第 14/15 轮的 grid+SLSQP 在 c=3/4/6 收敛到箱约束 γ+d=π 饱和的点, 并被误读为
"sup 落在 KKT 未覆盖的非容量边界上". 第 21 轮解析梯度 (g_d_grad) 裁决:
**饱和点从不最优** —— 从饱和类移 δ 质量到未饱和类, rest 熵贡献
δ·ln(π/δ) > 0, 交换实验实测改进 (c=3 α=0.87: δ=1e-3 改进 +1.8e-3).
SLSQP 卡墙机制: 前向差分在 r_q=0 处步进即越界 (score=-inf), 数值梯度
把墙当成合法 KKT 点. 族 S 的 γ/d = eMg/K^q 形状与真实 FOC 的
γ/d = eMg/(w y^q) 系统有别, 在 c=3/4/6 找不到驻点. 真相: sup 在
**支撑集上全内点** (r_q>0, γ_q>0, d_q>0, w>0), 由 FOC 一致族刻画.

## FOC 一致族 (第 21 轮推导)
内点平稳 ∂f/∂γ_q = ∂f/∂d_q = Λ 给出
  d_q = r_q K^q e^{-Λ},  γ_q = d_q/ρ_q,  ρ_q = w y^q e^{-M_g(q)},
  s_q = π_q e^{-Λ} u_q/(1+e^{-Λ} u_q),  u_q = K^q (1+1/ρ_q),
  K = y w/(c-δ_s),  w = c-2δ_s+2b,  y = δ_d/(δ_d-2b'),
b' 内点 FOC: 2b'/(y-1)² = w (闭式 z = w(√(1+4δ_d/w)-1)/2, b' = z²/(2w));
容量越界时取边界 b' = δ_d²/(2E_d). 不动点映射
T: (w,y,δ_s,γ,q̄,b') -> 同形, 由 broyden/anderson 多起点求根.

## 与旧机器的关系
g_d_foc 是 grid/族S 之外的第三个独立来源; g_d_sup = max(三者 + 全空间
精修) 是 sup 的严格下界 (可行点), 认证由 boundary_kkt_certify 给出.

**薄封装 (第 21 轮定稿)**: FOC 一致族映射与求解器已下沉核心库
`decycling.combinatorics.degcond` (foc_map / g_d_foc / g_d_sup /
alpha_d_sup, 含 ν 乘子的容量活跃变体与延拓兜底); 本脚本仅作留档驱动.

用法: python research/bounds/gd_foc_sup.py [--c 3,4,6] [--alphas 0.87,0.8]
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from decycling.paths import out as _out  # noqa: E402

from decycling.combinatorics import degcond as DG  # noqa: E402

foc_map = DG.foc_map
g_d_foc = DG.g_d_foc


CASES = {3.0: [0.87, 0.8], 4.0: [0.79], 6.0: [0.68], 8.0: [0.6, 0.5],
         10.0: [0.53]}


def main():
    cs = [3.0, 4.0, 6.0, 8.0, 10.0]
    if "--c" in sys.argv:
        i = sys.argv.index("--c")
        cs = [float(x) for x in sys.argv[i + 1].split(",")]
    rows = []
    for c in cs:
        for a in CASES.get(c, []):
            t0 = time.time()
            v, g_v, d_v, bp, info = g_d_foc(a, c, return_details=True)
            if g_v is None:
                print(f"c={c} α={a}: FOC 无收敛点 ({time.time()-t0:.0f}s)",
                      flush=True)
                rows.append(dict(c=c, alpha=a, foc=None))
                continue
            pi = DG.pois_profile(c, 40)
            s_ = g_v + d_v
            n_sat = int(np.sum((pi - s_) < 1e-9 * np.maximum(pi, 1e-300)))
            row = dict(c=c, alpha=a, foc=float(v),
                       gamma=float(g_v.sum()), d=float(d_v.sum()), bp=bp,
                       w=info["w"], y=info["y"], nu=float(info["state"][6]),
                       n_saturated=n_sat, secs=round(time.time() - t0, 1))
            rows.append(row)
            print(f"c={c} α={a}: FOC f={v:.8f} γ={row['gamma']:.4f} "
                  f"bp={bp:.4f} w={info['w']:.4f} ν={row['nu']:.1e} "
                  f"饱和类={n_sat} ({row['secs']}s)", flush=True)
            np.savez(_out("firstmoment", f"foc_point_c{c}_a{a}.npz"),
                         gamma=g_v, d=d_v, bp=bp, w=info["w"], y=info["y"],
                         c=c, alpha=a, f=v)
    p = _out("firstmoment", "foc_sup.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=1, ensure_ascii=False, default=float)
    print(f"-> {p}")


if __name__ == "__main__":
    main()
