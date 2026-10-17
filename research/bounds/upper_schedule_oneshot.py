# -*- coding: utf-8 -*-
"""
第 1 轮（上界侧）：bang-bang 自顶向下扫描是否是最优删除调度？

定理 D 的 one-shot 最优性有显式证明（单位顶点换到的超额削减 = d(d-1)/S1，
随 d 单调增）。但定理 D* 的**多轮**版本每轮带一次免费剥叶，而剥叶在临界
附近的放大效应是非线性的，单调性论证不再自动成立。本轮用数值搜索检验：
在流体极限下，是否存在比「整类自顶向下删」更便宜的调度。

被比较的调度：
  sweep      现行：J 自 jtop 递减，每轮整删度类 J，末轮取分数，每轮免费剥叶
  greedy     每步从「削减单位代价带来最大核质量下降」的度类上删一小份，
             再免费剥叶；步长自适应减半
  bottom     对照：自底向上删（预期更差，用于确认搜索方向没有搞反）

数学背景（用于判定搜索方向是否正确）：
  无剥叶时删一个度数 d 的顶点引起的 nu 变化为
      Delta(nu) = -d(d-1)/S1 + O(1/S1^2)      (S1 = sum_k k mu_k)
  与 nu 无关、随 d 单调增 —— 故 one-shot 的 bang-bang 自顶向下最优。
  带剥叶时该式不再成立，故需数值检验。
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import mathcore as mc

K = mc.KMAX
jj = np.arange(K + 1, dtype=float)


def _core_after(mu, keep):
    """keep = 度类保留比例向量 -> 删除并免费剥叶后的新核 (mu, mass)."""
    A = float(np.dot(jj, mu * keep))
    dbar = float(np.dot(jj, mu))
    if A <= 1e-15 or dbar <= 1e-15:
        return np.zeros(K + 1), 0.0
    raw = (mu * keep) @ mc.binom_rows(K, A / dbar)
    m, mass, _ = mc.peel(raw, K)
    m[0] = m[1] = 0.0
    return m, mass


def _terminal(mu, J, tol=1e-13):
    """核已在度类 J 上被整删时判死: 回退到该类的最小分数."""
    def mass_after(th):
        keep = np.ones(K + 1)
        keep[J:] = 0.0
        keep[J] = 1.0 - th
        return _core_after(mu, keep)[1]
    if mass_after(1.0) > tol:
        return float(mu[J + 1:].sum() + mu[J]), 1.0
    th = mc.solve_monotone(lambda t: mass_after(t) - tol, 0.0, 1.0)
    return float(mu[J + 1:].sum() + th * mu[J]), th


def schedule_sweep(c, tol=1e-13):
    """现行调度 (等价于 mathcore.multi_round)."""
    ac = mc.analytic_core(c)
    pi = mc.pois(ac["lam"], K)
    pi[0] = pi[1] = 0.0
    mu, _, _ = mc.peel(pi, K)
    mu[0] = mu[1] = 0.0
    cost = 0.0
    jtop = K
    while jtop > 2 and float(mu[jtop:].sum()) < 1e-14:
        jtop -= 1
    for J in range(jtop, 1, -1):
        keep = np.ones(K + 1)
        keep[J:] = 0.0
        mu_new, mass_new = _core_after(mu, keep)
        if mass_new <= tol:
            add, th = _terminal(mu, J, tol)
            return cost + add, J, th
        cost += float(mu[J:].sum())
        mu = mu_new
    return cost, None, None


def schedule_greedy(c, tol=1e-13, step0=0.25, min_step=1e-4, max_steps=4000):
    """每步选「单位代价核质量下降最大」的度类删一小份, 再免费剥叶."""
    ac = mc.analytic_core(c)
    pi = mc.pois(ac["lam"], K)
    pi[0] = pi[1] = 0.0
    mu, mass0, _ = mc.peel(pi, K)
    mu[0] = mu[1] = 0.0
    mass = mass0
    cost = 0.0
    step = step0
    for _ in range(max_steps):
        if mass <= tol:
            break
        best = None
        for J in range(2, K + 1):
            if mu[J] <= 1e-16:
                continue
            take = min(step, mu[J])
            if take <= 1e-16:
                continue
            keep = np.ones(K + 1)
            keep[J] -= take / mu[J]          # 从度类 J 删掉 take 的质量
            m2, mass2 = _core_after(mu, keep)
            gain = (mass - mass2) / take     # 单位代价的核质量下降
            if best is None or gain > best[0]:
                best = (gain, J, take, m2, mass2)
        if best is None:
            step = max(step * 0.5, min_step)
            if step <= min_step * 1.0001:
                break
            continue
        _, J, take, mu, mass = best
        mu[0] = mu[1] = 0.0
        cost += take
    return cost, mass


def schedule_bottom(c, tol=1e-13):
    """自底向上整类删 (对照)."""
    ac = mc.analytic_core(c)
    pi = mc.pois(ac["lam"], K)
    pi[0] = pi[1] = 0.0
    mu, _, _ = mc.peel(pi, K)
    mu[0] = mu[1] = 0.0
    cost = 0.0
    for J in range(2, K + 1):
        if float(mu[J:].sum()) <= 0:
            break
        keep = np.ones(K + 1)
        keep[J] = 0.0
        mu_new, mass_new = _core_after(mu, keep)
        cost += float(mu[J])
        if mass_new <= tol:
            return cost
        mu = mu_new
    return cost


if __name__ == "__main__":
    print(f"{'c':>5} {'u* sweep':>10} {'u greedy':>10} {'u bottom':>10} "
          f"{'greedy/sweep':>13} {'resid(greedy)':>14}")
    for c in (1.5, 2.0, 3.0, 4.0, 6.0, 8.0):
        a = schedule_sweep(c)[0]
        g, resid = schedule_greedy(c)
        b = schedule_bottom(c)
        print(f"{c:5.2f} {a:10.6f} {g:10.6f} {b:10.6f} {g / a:13.4f} "
              f"{resid:14.2e}", flush=True)
