# -*- coding: utf-8 -*-
"""
第 3 轮：连续流体极限的 ODE —— 直接刻画 eps -> 0 的极限, 不做外推.

## 推导 (本轮核心, 手稿定理 D** 的骨架)

状态: 核度分布 mu_k (k >= 2, 按原 n 计的密度), 记
    S = sum_k k mu_k   (半边质量)
    M = sum_k mu_k     (核质量)
    beta = 2 mu_2 / S  (边指向度 2 顶点的概率; 剥叶级联的分支因子)

一步: 从当前最高度类 J = max{k : mu_k > 0} 删去质量 dt, 然后均匀重连 + 剥叶.

**(a) 二项稀疏.** 删去的 dt 个顶点带走 J*dt 个 stub, 保留顶点的每条 stub
以概率 J*dt/S 指向被删 stub, 故残余度 ~ Binom(k, z), z = 1 - J*dt/S. 于是

    raw_k = sum_j mu'_j B_{j,k}(z),  mu' = mu - dt*1[J],

一阶展开 (用 dB_{j,k}/dz = j[B_{j-1,k-1} - B_{j-1,k}] 与 B_{j,k}(1) = 1[k=j]):

    D_k := d(raw_k)/d(dt) = -1[k=J] - (J/S) * G_k,   G_k := k mu_k - (k+1) mu_{k+1}.

注意 sum_k k D_k = -2J 而非 -J: 被删顶点的 J*dt 个 stub 与保留顶点损失的同量
stub 一起退出配对 (被删-被删边仅 O(dt^2)). 这一条已用有限差分核对.

**(b) 剥叶级联.** 令 eta = 随机边指向被剥离部分的概率, 则 zeta = 1 - eta, 且

    eta = sum_{k>=1} (k raw_k / S') eta^{k-1},   S' = sum_k k raw_k.

设 eta = e*dt. 一阶: raw_1 = dt * D_1 = dt * (J/S) * 2 mu_2, 故
    e (1 - beta) = 2 J mu_2 / S^2   =>   e = J beta / (S (1-beta)).

**(c) 合并.** mu^{new}_k = sum_j raw_j B_{j,k}(1 - eta), 展开得

    d mu_k / dt = -1[k=J] - (J/S + e) G_k = -1[k=J] - (J / (S (1-beta))) G_k.

**(d) 核质量.** sum_{k>=2} G_k = 2 mu_2, 故

    dM/dt = -(1 + J beta / (1 - beta)).

即每删 1 个顶点, 核质量下降 1 + J*beta/(1-beta): 1 个直接删除 + J*beta/(1-beta)
个级联剥离. **该效率随 J 单调增** (beta 只依赖状态, 不依赖 J), 故在流体极限下
"删当前最高核度顶点" 是局部规则类中的最优选择 —— 这正面回答了第 1 轮提出的问题,
也说明现行 bang-bang 整类扫描 (sweep) 严格次优.

**(e) 与 sweep 的差别.** sweep 一次性删掉 {d >= J} 整类; 连续策略每删一份就重算
核度, 删除集是自适应定义的 D = {d_0 >= J_0} u {d_1 >= J_1} u ... . ODE 的第二项
(漂移项, 正比于 G_k) 编码的正是这种自适应.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

from decycling import mathcore as mc

K = mc.KMAX
IDX = np.arange(K + 1, dtype=float)


def start_mu(c):
    """初始核度分布: Poisson(lam) 去掉度 0,1 后取 2-核 (幂等, 故即其自身)."""
    ac = mc.analytic_core(c)
    pi = mc.pois(ac["lam"], K)
    pi[0] = pi[1] = 0.0
    mu, mass, _ = mc.peel(pi, K)
    mu[0] = mu[1] = 0.0
    return mu, float(mu.sum())


def _G(mu):
    """G_k = k mu_k - (k+1) mu_{k+1}, k = 0..K."""
    G = IDX * mu
    G[:-1] -= IDX[1:] * mu[1:]
    return G


def ode(c, dt0=1e-3, tol=1e-14, rel=0.02, max_steps=20_000_000, trace=False,
        floor=1e-14):
    """积分连续流体 ODE 直至核死亡. 返回 (cost, 信息字典).

    [2026-08-31 第六轮整理] 积分器本体已下沉到 `decycling.mathcore.u_fluid`
    (与 `ode_policy` 合并为同一实现, 由 `policy` 参数选择删除的核度类).
    本函数保留为第 3 轮的调用入口, 语义与整理前逐位一致; `trace` 参数已无
    外部调用, 保留仅为签名兼容 (不再产生 hist).

    dt 自适应: 每步取 min(使 mu[J] 恰好着陆的步长, 相对步长 rel*M/|dM/dt|, dt0).

    `floor`: 度类质量低于此值即清零. 必须做 —— Poisson 尾在 k 接近 KMAX 处的
    浮点噪声 (~1e-300) 会把 "当前最高核度 J" 污染成 J~200, 而 J 出现在漂移
    强度 J/(S(1-beta)) 中, 会被放大成错误的动力学 (实测 c=1.5 处使 dM/dt 的
    有限差分核对误差达 31%). 该阈值的相对量级 (1e-14 / 核质量 ~0.2) 远低于
    任何有意义的质量.
    """
    cost, info = mc.u_fluid(c, rel=rel, tol=tol, floor=floor, dt0=dt0,
                            max_steps=max_steps, policy="top")
    info["hist"] = []
    return cost, info


def _pick_J(mu, policy, floor):
    """[已下沉] 见 decycling.mathcore._pick_J; 本别名保留历史调用点."""
    return mc._pick_J(mu, policy, floor)


def ode_policy(c, policy="top", dt0=1e-4, tol=1e-14, rel=0.01,
               max_steps=5_000_000, floor=1e-14):
    """通用调度: 每步由 policy 选定被删的度类 J, 然后按同一 ODE 演化.

    用于检验 '删当前最高核度' 是否只是每步贪心, 还是真正在调度层面最优.
    瞬时效率 E(J) = 1 + J*beta/(1-beta) 随 J 单调增, 但删不同 J 会把状态
    (尤其是 beta 与 J_max) 带到不同轨迹, 故贪心的最优性需要数值检验:
    代价 = int dM / E, 而削峰会降低未来的 J_max.

    [2026-08-31 第六轮整理] 本体下沉到 decycling.mathcore.u_fluid(policy=...).
    """
    return mc.u_fluid(c, rel=rel, tol=tol, floor=floor, dt0=dt0,
                      max_steps=max_steps, policy=policy)


def eps_policy(c, eps, max_rounds=2_000_000):
    """对照: 有限 eps 的离散流体模拟 (与 research.bounds.upper_schedule_adaptive.policy_absolute 同)."""
    def peel_after(mu, keep):
        A = float(np.dot(IDX, mu * keep))
        dbar = float(np.dot(IDX, mu))
        if A <= 1e-15 or dbar <= 1e-15:
            return np.zeros(K + 1), 0.0
        raw = (mu * keep) @ mc.binom_rows(K, A / dbar)
        m, mass, _ = mc.peel(raw, K)
        m[0] = m[1] = 0.0
        return m, mass

    mu, mass = start_mu(c)
    cost = 0.0
    for _ in range(max_rounds):
        if mass <= 1e-13:
            break
        keep = np.ones(K + 1)
        acc = 0.0
        for j in range(K, 1, -1):
            if mu[j] <= 1e-18:
                continue
            if acc + mu[j] >= eps - 1e-18:
                keep[j] = max(0.0, 1.0 - (eps - acc) / mu[j])
                keep[j + 1:] = 0.0
                break
            acc += mu[j]
            keep[j] = 0.0
        removed = float(np.sum(mu * (1.0 - keep)))
        if removed <= 0:
            break
        mu, mass = peel_after(mu, keep)
        cost += removed
    return cost


def fd_check(c, h=1e-7, floor=1e-14, J=None, at=None):
    """有限差分核对 d mu_k / dt 与 dM/dt 的解析式 (独立于 ODE 积分器).

    **必须显式指定 J (或 at=None 时用最高度类), 并且 h << mu_J.** 原因:
    初始核度分布的 Poisson 尾使 "最高核度类" 的质量只有 ~1e-14 (c=3 时
    mu_23 = 5e-14), 在它上面做有限差分测到的是 peel 的浮点噪声而非导数
    (实测 h=1e-7 时相对误差 7%..100%, 且随 h 减小不收敛). 用有充足质量的
    中间度类 (mu_J ~ 1e-3) 才能干净地检验解析式.

    `at`: 若给出, 则在该度分布 (ODE 积分的某个中间状态) 处核对, 而非初态.

    **必须用单边差分 (M(h) - M(0)) / h, 不能用中心差分.** 中心差分的负方向
    keep[J] = 1 + h/mu_J > 1 使 A > S, 二项稀疏因子 A/S > 1 无意义, 且 peel
    对 "往度类里加顶点" 没有对应的级联; 实测中心差分给出 24% 的系统性误差
    且不随 h -> 0 收敛. 单边差分 + h -> 0 时收敛到解析值 6 位有效数字.
    """
    if at is not None:
        mu = np.asarray(at, dtype=float).copy()
    else:
        mu, M = start_mu(c)
    mu[mu < floor] = 0.0
    S = float(np.dot(IDX, mu))
    beta = 2.0 * mu[2] / S
    if J is None:
        J = int(np.nonzero(mu[2:])[0][-1]) + 2
    assert h < 1e-2 * mu[J], f"h={h:.2e} 相对 mu[{J}]={mu[J]:.2e} 太大"

    def step(dt):
        keep = np.ones(K + 1)
        keep[J] = 1.0 - dt / mu[J]      # 只从度类 J 删 dt, 更高类保持不动
        A = float(np.dot(IDX, mu * keep))
        raw = (mu * keep) @ mc.binom_rows(K, A / S)
        m, mass, _ = mc.peel(raw, K)
        m[0] = m[1] = 0.0
        return m, mass

    _, M0 = step(0.0)
    _, Mp = step(h)
    dM_fd = (Mp - M0) / h
    dM_an = -(1.0 + J * beta / (1.0 - beta))

    mp, _ = step(h)
    m0, _ = step(0.0)
    dmu_fd = (mp - m0) / h
    G = _G(mu)
    dmu_an = -(J / (S * (1.0 - beta))) * G
    dmu_an[J] -= 1.0
    dmu_an[:2] = 0.0
    k = np.argmax(np.abs(dmu_an))
    return dict(c=c, J=J, beta=beta, S=S,
                dM_fd=dM_fd, dM_an=dM_an, dM_relerr=abs(dM_fd - dM_an) / abs(dM_an),
                dmu_relerr=float(np.max(np.abs(dmu_fd - dmu_an)) /
                                 max(np.max(np.abs(dmu_an)), 1e-30)),
                argmax_k=int(k))


if __name__ == "__main__":
    print("== 有限差分核对解析导数 (h=1e-7) ==")
    for c in (1.5, 3.0, 8.0):
        d = fd_check(c)
        print(f"c={c:4.1f}  J={d['J']:3d} beta={d['beta']:.6f}  "
              f"dM: fd={d['dM_fd']:+.8f} an={d['dM_an']:+.8f} "
              f"relerr={d['dM_relerr']:.2e}   dmu relerr={d['dmu_relerr']:.2e}")

    print("\n== ODE 步长收敛 (c=3) ==")
    for dt0 in (1e-2, 1e-3, 1e-4, 1e-5):
        for rel in (0.05, 0.02, 0.005):
            v, info = ode(3.0, dt0=dt0, rel=rel)
            print(f"dt0={dt0:8.1e} rel={rel:6.3f}  cost={v:.8f} "
                  f"steps={info['steps']:8d} M_final={info['M_final']:.2e} "
                  f"crit={info['critical'] is not None}")

    print("\n== ODE vs 有限 eps 离散模拟 ==")
    print(f"{'c':>5} {'ODE':>12} {'eps=1e-3':>12} {'eps=1e-4':>12} {'eps=1e-5':>12}")
    for c in (1.5, 2.0, 3.0, 8.0):
        v, _ = ode(c, dt0=1e-3, rel=0.01)
        row = [f"{v:12.7f}"]
        for eps in (1e-3, 1e-4, 1e-5):
            row.append(f"{eps_policy(c, eps):12.7f}")
        print(f"{c:5.2f} " + " ".join(row), flush=True)
