# -*- coding: utf-8 -*-
"""
第 2 轮（上界侧，改）：多轮删除的**自适应策略族**中, 现行策略是否最优？

关键观察（本轮先弄清的机理）：
  2-核唯一, 故「删 A 再剥叶、再删 B 再剥叶」与「一次性删 A∪B 再剥叶」
  得到同一个 2-核 —— 剥叶频率本身不带来收益。多轮算法相对单次删除的收益
  来自**删除集是自适应定义的**：
      D = {d_0 >= J_0} ∪ {d_1 >= J_1} ∪ ...     (d_i = 第 i 轮残余核内的度数)
  而不是「原核度 >= J」。因此按「原核度」参数化的删除向量只能表达单次删除
  （第 2 轮前一版正是因此退化成了 u_core）。

故本轮在**策略族**上搜索。策略 (q)：每轮删掉当前核中按度数从高到低的前 q
比例（顶点数比例），然后免费剥叶，重复至核死。q -> 0 时退化为连续流体极限，
q 大到覆盖整个最高度类时即现行策略。

同时也扫「每轮删固定绝对质量 eps*n」这一族。
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import mathcore as mc

K = mc.KMAX
jj = np.arange(K + 1, dtype=float)
TOL = 1e-13


def _peel_after(mu, keep):
    A = float(np.dot(jj, mu * keep))
    dbar = float(np.dot(jj, mu))
    if A <= 1e-15 or dbar <= 1e-15:
        return np.zeros(K + 1), 0.0
    raw = (mu * keep) @ mc.binom_rows(K, A / dbar)
    m, mass, _ = mc.peel(raw, K)
    m[0] = m[1] = 0.0
    return m, mass


def _top_fraction_keep(mu, q):
    """返回 keep 向量：删掉按度数从高到低的 q 比例顶点质量（末类取分数）。"""
    keep = np.ones(K + 1)
    total = float(mu.sum())
    need = q * total
    if need <= 0:
        return keep
    acc = 0.0
    for j in range(K, 1, -1):
        if mu[j] <= 1e-18:
            continue
        if acc + mu[j] >= need - 1e-18:
            keep[j] = max(0.0, 1.0 - (need - acc) / mu[j])
            keep[j + 1:] = 0.0
            return keep
        acc += mu[j]
        keep[j] = 0.0
    return keep


def start_mu(c):
    ac = mc.analytic_core(c)
    pi = mc.pois(ac["lam"], K)
    pi[0] = pi[1] = 0.0
    mu, mass, _ = mc.peel(pi, K)
    mu[0] = mu[1] = 0.0
    return mu, mass


def policy_fraction(c, q, max_rounds=200000):
    """每轮删当前核的前 q 比例（按度降序），再免费剥叶。返回 (代价, 轮数)."""
    mu, mass = start_mu(c)
    cost = 0.0
    rounds = 0
    while mass > TOL and rounds < max_rounds:
        keep = _top_fraction_keep(mu, q)
        removed = float(np.sum(mu * (1.0 - keep)))
        if removed <= 0:
            break
        mu, mass = _peel_after(mu, keep)
        cost += removed
        rounds += 1
    return cost, rounds


def policy_absolute(c, eps, max_rounds=200000):
    """每轮删固定绝对质量 eps（按原 n 计），再免费剥叶。"""
    mu, mass = start_mu(c)
    cost = 0.0
    rounds = 0
    while mass > TOL and rounds < max_rounds:
        keep = np.ones(K + 1)
        need = eps
        acc = 0.0
        for j in range(K, 1, -1):
            if mu[j] <= 1e-18:
                continue
            if acc + mu[j] >= need - 1e-18:
                keep[j] = max(0.0, 1.0 - (need - acc) / mu[j])
                keep[j + 1:] = 0.0
                break
            acc += mu[j]
            keep[j] = 0.0
        removed = float(np.sum(mu * (1.0 - keep)))
        if removed <= 0:
            break
        mu, mass = _peel_after(mu, keep)
        cost += removed
        rounds += 1
    return cost, rounds


def schedule_sweep(c):
    """现行策略：每轮整删当前最高度类，末轮取分数。= mathcore.multi_round"""
    return mc.multi_round(c)[0]


if __name__ == "__main__":
    cs = (1.5, 3.0, 8.0)
    print("== 策略族 A：每轮删当前核的前 q 比例 ==")
    print(f"{'q':>8} " + " ".join(f"{'c=' + str(c):>12}" for c in cs))
    qs = [0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001]
    best = {c: (None, float("inf")) for c in cs}
    for q in qs:
        row = []
        for c in cs:
            v, r = policy_fraction(c, q)
            row.append(v)
            if v < best[c][1]:
                best[c] = (f"q={q}", v)
        print(f"{q:8.3f} " + " ".join(f"{x:12.6f}" for x in row), flush=True)
    print("\n== 策略族 B：每轮删固定绝对质量 eps ==")
    print(f"{'eps':>10} " + " ".join(f"{'c=' + str(c):>12}" for c in cs))
    for eps in (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5):
        row = []
        for c in cs:
            v, r = policy_absolute(c, eps)
            row.append(v)
            if v < best[c][1]:
                best[c] = (f"eps={eps}", v)
        print(f"{eps:10.1e} " + " ".join(f"{x:12.6f}" for x in row), flush=True)

    print("\n== 对照：现行 bang-bang 扫描 ==")
    for c in cs:
        s = schedule_sweep(c)
        print(f"c={c:4.1f}: sweep={s:.6f}  最好策略={best[c][0]} -> {best[c][1]:.6f}"
              f"  比 sweep {'好' if best[c][1] < s else '差'} "
              f"{(best[c][1] - s) / s:+.4%}")
