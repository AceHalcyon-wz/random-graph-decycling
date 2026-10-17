"""R409：伪森林流体上界 u_pf(c) —— 定理 D** 流体的"提前停机"版。

机制：定理 D** 的流体（逐份删最高核度 + 重连 + 剥叶）一直删到 2-核死亡才停，
得森林去环上界 u_∞。若在"残余核全部为度-2（即核 = 不相交环并）"时停机，残余图
已是伪森林 ⟹ 删除量是**伪森林去环数 E₀ 的上界** u_pf；再由 R404-A（φ ≤ E₀ + ν，
ν=O(n/log n)）得 **φ/n ≤ u_pf + o(n)** —— 一个严格优于 u_∞ 的 φ 上界。

停机判据：β := 2μ₂/S = 1 ⟺ 核全为度-2；实现上等价于 Σ_{k≥3} μ_k < ε。

验证锚点：d=3 正则应给 E₀=φ=⌈(n+2)/4⌉/n→1/4（退化：正则图 2-核=全图，删到
全度-2 时每个顶点度恰 2，即删去 1/4 顶点 ⟹ u_pf(3)=0.25 精确）。
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling import mathcore as mc
from decycling.paths import out

K = mc.KMAX
IDX = np.arange(K + 1, dtype=float)


def _G(mu):
    G = IDX * mu
    G[:-1] -= IDX[1:] * mu[1:]
    return G


def start_mu(c):
    ac = mc.analytic_core(c)
    pi = mc.pois(ac["lam"], K)
    pi[0] = pi[1] = 0.0
    mu, mass, _ = mc.peel(pi, K)
    mu[0] = mu[1] = 0.0
    return mu, float(mu.sum())


def start_mu_reg(d):
    mu = np.zeros(K + 1)
    mu[d] = 1.0
    return mu, 1.0


def u_pf(c=None, d=None, dt0=1e-4, tol=1e-13, floor=1e-14, max_steps=4_000_000,
         eps_core=1e-12):
    """积分流体 ODE 至核全度-2 停机；返回 (u_pf, u_inf, 信息)。"""
    mu, mass = start_mu(c) if c is not None else start_mu_reg(d)
    cost = 0.0
    u_pf_val = None
    info = dict()
    S = float(np.dot(IDX, mu))
    beta = 2.0 * mu[2] / S if S > 0 else 0.0
    for it in range(max_steps):
        if mass <= tol:
            if u_pf_val is None:
                u_pf_val = cost
            break
        J = int(np.nonzero(mu > floor)[0][-1])
        # 提前停机：核全为度-2
        if u_pf_val is None and J <= 2:
            u_pf_val = cost
        S = float(np.dot(IDX, mu))
        beta = 2.0 * mu[2] / S if S > 0 else 1.0
        G = _G(mu)
        drift = -(1.0 + J * beta / (1.0 - beta)) if beta < 1.0 else -1e300
        # 自适应步长
        dt = min(dt0, rel_step := max(mass * 0.01, 1e-12) / abs(drift))
        if mu[J] < dt:
            dt = max(mu[J], 0.0)
        if dt <= 0:
            break
        # 显式 Euler
        dmu = -1.0 * (IDX == J) - (J / (S * (1.0 - beta))) * G
        mu = mu + dt * dmu
        mu = np.clip(mu, 0.0, None)
        mu[mu < floor] = 0.0
        mu[0] = mu[1] = 0.0
        cost += dt
        mass = float(mu.sum())
        if it % 200_000 == 0:
            pass
    return (u_pf_val if u_pf_val is not None else cost), cost, info


def run(cs=(3.0, 4.0, 6.0, 8.0, 10.0)):
    rows = []
    for c in cs:
        upf, uinf, _ = u_pf(c=c)
        # 上界侧对照 u_∞ 权威值
        cost, _ = mc.u_fluid(c)
        rows.append(dict(c=c, u_pf=upf, u_inf_mine=uinf, u_inf_authority=float(cost)))
        print(f"  c={c}: u_pf={upf:.5f}  u_inf={float(cost):.5f}  "
              f"gain={float(cost) - upf:.5f}", flush=True)
    # 正则 d=3 校准
    upf3, uinf3, _ = u_pf(d=3)
    print(f"  d=3 校准: u_pf={upf3:.5f} (应=0.25)  u_inf={uinf3:.5f}")
    rows.append(dict(d=3, u_pf=upf3, u_inf=uinf3))
    path = out("analytic", "upper_fluid_pseudoforest.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1, ensure_ascii=False)
    return rows, path


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--c", type=float, nargs="+", default=[3.0, 4.0, 6.0, 8.0, 10.0])
    a = ap.parse_args()
    rows, path = run(tuple(a.c))
    print("saved", path)
