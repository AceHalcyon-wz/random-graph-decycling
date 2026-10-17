# -*- coding: utf-8 -*-
"""
解析常数 (双精度). 手稿定理 A/B/C/D/D* 中出现的全部常数的唯一实现.

对应关系:
  rho_of_c / core      2-核 BP 不动点 rho = 1 - e^{-c rho} 及其派生量
  psi_const            定理 A 的 whp 常数 Psi(c)
  alpha_star           定理 B 的 alpha*(c) (一阶矩 / 退火下界)
  r_const / q_comp     命题 C 的上界常数 r(c) = (c-2)/2 + q(c)
  one_shot             定理 D 的 bang-bang 单次度阈值删除
  u_oneshot_G / _core  分别按全图度数 / 核度数
  multi_round          定理 D* 的 2-核迭代删除 (依赖核递归输入 (F2'))
  multi_nopeel*        无中间剥叶的迭代删除 (仅需定理 D 的工具)
  new_bound            小 c 的核构造界

实现要点
--------
* **剥离不动点用凹性二分, 不用 Picard 迭代.** 令
  h(z) = sum_k w_k (1-(1-z)^{k-1}) - z,  w_k = k*rho_k / sum_j j*rho_j.
  h 在 [0,1] 上凹 (每一项 -(1-z)^{k-1} 凹), h(0)=0, h(1) = -w_1 <= 0,
  h'(z) = sum_k w_k (k-1)(1-z)^{k-2} - 1 单调递减. 故:
    - h'(0) = nu - 1 <= 0  (次临界)  -> 最大根为 0, 2-核为空;
    - 否则 h 先升后降, 在 (0,1] 内有唯一根, 先二分 h' 定位峰值、
      再二分 h 定位该根.
  两个二分都作用在单调函数上, 与初值无关, 因此是收敛的.

  原先的 Picard 迭代 (z <- phi(z), 从 z=1 出发, 4000 次) 在**临界附近**
  不收敛: 真实不动点为 0 时它以 O(1/t) 速度趋近, 4000 步后仍残留
  O(1e-2) 量级的 z, 于是报出一个虚假的正核质量, 使定理 D* 的末轮
  分数 theta 被高估 (例如 c=1.05 处 theta* = 0.5275 而非 0.5000,
  u* 高估 5%). 现在的值对 '核已死亡' 容差 tol 在 1e-9..1e-16 上变动
  时只差 1e-6 相对量, 且满足幂等性 (核的核 = 核) 到机器精度.
"""
import numpy as np
from math import exp, expm1, log, lgamma, sqrt

#: 度数截断. Poisson(lam) 在 j > KMAX 的质量对本项目关心的 lam <= 20 可忽略.
KMAX = 220


# ----------------------------------------------------------------------------
# 基础工具
# ----------------------------------------------------------------------------

def pois(lam, K=KMAX):
    """Poisson(lam) 在 0..K 的概率质量 (对数域计算). lam >= 0."""
    if lam <= 0.0:
        p = np.zeros(K + 1)
        p[0] = 1.0
        return p
    j = np.arange(K + 1, dtype=float)
    lg = np.array([lgamma(i + 1) for i in range(K + 1)])
    return np.exp(-lam + j * np.log(lam) - lg)


def bisect(f, lo, hi, it=200):
    """二分求根. 端点同号时抛 ValueError —— 静默返回 None 会掩盖模型错误."""
    flo, fhi = f(lo), f(hi)
    if flo == 0.0:
        return lo
    if fhi == 0.0:
        return hi
    if flo * fhi > 0:
        raise ValueError(f"bisect: no sign change on [{lo}, {hi}] "
                         f"(f={flo:g}, {fhi:g})")
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if fm == 0.0:
            return mid
        if flo * fm < 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


def solve_monotone(f, lo, hi, it=80):
    """在 [lo, hi] 上求 f 的 (符号变化) 根; f 单调时无根即返回对应端点.

    用于 '逐步加码删除直至核死亡' 型搜索: f(lo) > 0 > f(hi) 时二分;
    否则返回 hi (无解意味着即使删满也不够/或一步就够, 由调用方判定).
    """
    flo, fhi = f(lo), f(hi)
    if flo <= 0.0:
        return lo
    if fhi >= 0.0:
        return hi
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def H_binary(a):
    """二元熵 (自然对数)."""
    return -(a * log(a) + (1 - a) * log(1 - a))


def binom_rows(K, z):
    """下三角矩阵 B[i, k] = C(i,k) z^k (1-z)^(i-k)."""
    B = np.zeros((K + 1, K + 1))
    B[0, 0] = 1.0
    for i in range(1, K + 1):
        B[i, : i + 1] = B[i - 1, : i + 1] * (1 - z)
        B[i, 1 : i + 1] += B[i - 1, : i] * z
    return B


# ----------------------------------------------------------------------------
# 2-核不动点与剥叶
# ----------------------------------------------------------------------------

def rho_of_c(c):
    """rho = 1 - e^{-c rho} 的最大根 (c > 1); c <= 1 时返回 0.

    f(r) = -expm1(-c r) - r 凹, f(0) = 0, f'(0) = c - 1.
    用 expm1 而非 1 - exp(...) 以免 c -> 1+ 时的灾难性抵消.
    由 1 - e^{-x} >= x - x^2/2 可得 f(r) >= r[(c-1) - c^2 r/2], 故
    a = (c-1)/c^2 处必有 f > 0, 取 [a, 1] 为 bracket.
    """
    if c <= 1.0:
        return 0.0
    f = lambda r: -expm1(-c * r) - r
    a = (c - 1.0) / (c * c)
    if f(a) <= 0.0:
        # c 与 1 的差距已在双精度分辨率以下: rho 与 0 不可区分
        return 0.0
    return bisect(f, a, 1.0)


def analytic_core(c):
    """2-核常量字典: rho, lam = c*rho, n2, m2, r = m2 - n2 (全部按全图 n 计)."""
    rho = rho_of_c(c)
    lam = c * rho
    if lam <= 0.0:
        return dict(rho=0.0, lam=0.0, n2=0.0, m2=0.0, r=0.0)
    e = exp(-lam)
    n2 = 1.0 - e * (1.0 + lam)
    m2 = c * rho * rho / 2.0
    return dict(rho=rho, lam=lam, n2=n2, m2=m2, r=m2 - n2)


def _h_and_dh(w1, idx, z):
    """h(z) = sum_k w_k (1-(1-z)^{k-1}) - z 与 h'(z). 要求 w1 不含 k=0 项."""
    b = 1.0 - z
    if b <= 0.0:
        # z == 1: 只有 k=2 项在 h' 中存活 (0^0 = 1)
        phi = float(np.dot(w1, np.where(idx >= 2.0, 1.0, 0.0)))
        dphi = float(w1[1]) if len(w1) > 1 else 0.0
        return phi - 1.0, dphi - 1.0
    p0 = 1.0 - b ** (idx - 1.0)
    p1 = np.where(idx >= 2.0,
                  (idx - 1.0) * b ** np.maximum(idx - 2.0, 0.0), 0.0)
    return float(np.dot(w1, p0)) - z, float(np.dot(w1, p1)) - 1.0


def core_zeta(rho, K=KMAX, it=60):
    """剥离消息不动点 zeta = P(随机边指向 2-核) 的最大根. 见模块 docstring."""
    rho = np.asarray(rho, dtype=float)[:K + 1]
    d = np.arange(K + 1, dtype=float)
    dbar = float(np.dot(d, rho))
    if dbar <= 1e-15:
        return 0.0
    w = d * rho / dbar
    idx = np.arange(1, K + 1, dtype=float)
    w1 = w[1:]
    h = lambda z: _h_and_dh(w1, idx, z)[0]
    dh = lambda z: _h_and_dh(w1, idx, z)[1]

    if dh(0.0) <= 0.0:          # 次临界: 唯一根为 0, 2-核为空
        return 0.0
    if dh(1.0) >= 0.0:          # w_2 == 1 (退化的全 2-核): 根在 1
        return 1.0
    lo, hi = 0.0, 1.0           # h' 递减且 h'(0) > 0 > h'(1): 定位峰值
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if dh(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    z_pk = 0.5 * (lo + hi)
    if h(z_pk) <= 0.0:
        return z_pk
    lo, hi = z_pk, 1.0          # h 在 [z_pk, 1] 上递减: 定位最大根
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        if h(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def peel(rho, K=KMAX):
    """配置模型 (顶点度密度 rho[0..K]) 的 2-核.

    返回 (mu, mass, zeta): mu[k] (k >= 2) 为核度 k 的顶点密度,
    mass = sum(mu), zeta 为剥离不动点. 幂等: peel(peel(rho)[0]) == peel(rho)[0].
    """
    rho = np.asarray(rho, dtype=float)[:K + 1]
    z = core_zeta(rho, K)
    mu = rho @ binom_rows(K, z)
    mu[0] = 0.0
    mu[1] = 0.0
    return mu, float(mu.sum()), z


# ----------------------------------------------------------------------------
# 定理 A 与命题 C
# ----------------------------------------------------------------------------

def psi_const(c, K=KMAX):
    """定理 A: 自最高核度向下累计 (j-1)*Pois(lam)[j] 直至覆盖 r(c),
    边界度类取分数. 按全图 n 计."""
    ac = analytic_core(c)
    lam, r = ac["lam"], ac["r"]
    if r <= 0.0 or lam <= 0.0:
        return 0.0
    pi = pois(lam, K)
    pi[0] = pi[1] = 0.0
    acc = 0.0
    t = 0.0
    for j in range(K, 1, -1):
        w = (j - 1) * pi[j]
        if acc + w >= r - 1e-15:
            return float(t + (r - acc) / (j - 1))
        acc += w
        t += pi[j]
    return float(t)


def r_const(c, K=KMAX):
    """命题 C 的核超额常数 r(c) = m2 - n2 = (c-2)/2 + q(c)."""
    return analytic_core(c)["r"]


def q_comp(c):
    """树分量密度级数 sum_{k>=1} k^{k-2} c^{k-1} e^{-ck} / k! (对数域防溢出)."""
    s = 0.0
    for k in range(1, 600):
        term = exp((k - 2) * log(k) + (k - 1) * log(c) - c * k - lgamma(k + 1))
        s += term
        if k > 30 and term < 1e-14:
            break
    return s


# ----------------------------------------------------------------------------
# 定理 B: 一阶矩 / 退火下界
# ----------------------------------------------------------------------------

def g_theoremB(a, c):
    """g(alpha) = H(alpha) - c*alpha^2/2 + alpha*ln(c*alpha) + 1/(2c)."""
    if a <= 0 or a >= 1:
        return 0.0
    return H_binary(a) - c * a * a / 2 + a * log(c * a) + 1.0 / (2 * c)


def alpha_star(c):
    """g 在 (1/c, 1) 内的唯一根 (g 严格凹, g(1/c) > 0, g(1) < 0).

    区间非空的充要条件是 c > 1 (否则 1/c >= 1). 返回下界 1 - alpha*(c)
    的调用方须自行处理 c <= 1 的情形.
    """
    if c <= 1.0:
        raise ValueError(f"alpha_star: 需要 c > 1 (got {c})")
    lo, hi = 1.0 / c, 1.0 - 1e-13
    glo, ghi = g_theoremB(lo, c), g_theoremB(hi, c)
    if glo <= 0 or ghi >= 0:
        raise ValueError(f"alpha_star: 根前提失效 c={c} g(1/c)={glo} g(1)={ghi}")
    return bisect(lambda a: g_theoremB(a, c), lo, hi, 300)


# ----------------------------------------------------------------------------
# 定理 D: 单次度阈值删除
# ----------------------------------------------------------------------------

def one_shot(dist, D_target, K=KMAX):
    """最小化 sum_j dist_j q_j, 约束 sum_j dist_j (1-q_j) j(j-1) <= D_target.

    自顶向下 bang-bang (阈值越高, 单位顶点换到的超额越多, 故越便宜).
    返回 (cost, J, theta): J 为部分删除的度类, theta 为其删除比例.
    """
    j = np.arange(K + 1, dtype=float)
    w = dist * j * (j - 1)              # 度类 j 贡献的超额质量
    need = float(w.sum()) - D_target    # 必须删掉的超额量
    if need <= 0:
        return 0.0, None, 0.0
    tail = np.cumsum(w[::-1])[::-1]     # tail[J] = sum_{j>=J} w_j
    J = None
    for jj in range(K, 1, -1):
        if tail[jj] >= need:
            J = jj
            break
    if J is None:
        return float(dist.sum()), K, 1.0
    removed_above = float(tail[J + 1]) if J + 1 <= K else 0.0
    theta = (need - removed_above) / w[J]
    theta = min(1.0, max(0.0, theta))
    cost = float(dist[J + 1:].sum()) + theta * dist[J]
    return cost, J, theta


def u_oneshot_G(c, K=KMAX):
    """定理 D 的 u_1(c): 按全图度数单次删除. 返回 (cost, J, theta)."""
    p = pois(c, K)
    D = float(np.dot(np.arange(K + 1, dtype=float), p))   # = c
    return one_shot(p, D, K)


def u_oneshot_core(c, K=KMAX):
    """按核度数单次删除的变体. 返回 (cost, J, theta)."""
    ac = analytic_core(c)
    pi = pois(ac["lam"], K)
    pi[0] = pi[1] = 0.0
    D = float(np.dot(np.arange(K + 1, dtype=float), pi))  # = lam(1 - e^-lam)
    return one_shot(pi, D, K)


# ----------------------------------------------------------------------------
# 定理 D*: 2-核上的多轮迭代删除 (依赖核递归输入 (F2'))
# ----------------------------------------------------------------------------

def multi_round(c, K=KMAX, tol=1e-13):
    """逐类删除最高核度, 每轮免费剥叶, 直至核死亡; 末轮只删所需分数.

    tol 为判定 '核已死亡' 的密度阈值. 结果对该阈值不敏感 (1e-9..1e-16
    之间相对差 < 1e-6), 因为末轮停在的正是 nu = 1 的临界点.

    返回 (cost, J_last, theta_last).
    """
    ac = analytic_core(c)
    pi = pois(ac["lam"], K)
    pi[0] = pi[1] = 0.0
    mu, _, _ = peel(pi, K)              # pi 已是核 -> mu == pi
    mu[0] = mu[1] = 0.0
    j = np.arange(K + 1, dtype=float)
    cost = 0.0
    jtop = K
    while jtop > 2 and float(mu[jtop:].sum()) < 1e-14:
        jtop -= 1

    def core_after(keep):
        """keep[k] in [0,1]: 度类 k 的保留比例. 返回删除后新核的 (mu, mass)."""
        A = float(np.dot(j, mu * keep))
        dbar = float(np.dot(j, mu))
        if A <= 1e-15 or dbar <= 1e-15:
            return np.zeros(K + 1), 0.0
        raw = (mu * keep) @ binom_rows(K, A / dbar)
        m, mass, _ = peel(raw, K)
        m[0] = m[1] = 0.0
        return m, mass

    for J in range(jtop, 1, -1):
        s = np.ones(K + 1)
        s[J:] = 0.0                     # 删掉度数 >= J 的全部顶点
        mu_new, mass_new = core_after(s)
        if mass_new <= tol:             # 整删 J 类即已足够 -> 回撤到分数
            def f(th):
                s2 = np.ones(K + 1)
                s2[J:] = 0.0
                s2[J] = 1.0 - th
                return core_after(s2)[1]
            th = 1.0 if f(1.0) > tol else solve_monotone(
                lambda t: f(t) - tol, 0.0, 1.0)
            cost += float(mu[J + 1:].sum()) + th * float(mu[J])
            return cost, J, th
        cost += float(mu[J:].sum())
        mu = mu_new
    return cost, None, None


# ----------------------------------------------------------------------------
# 定理 D**: 连续流体删除 (每步删当前最高核度顶点 + 免费剥叶)
# ----------------------------------------------------------------------------

def core_profile(c, K=KMAX):
    """2-核的核度分布 mu_k (k >= 2), 按全图 n 计的密度 (未归一化, sum = n2(c)).

    G(n,c/n) 的 2-核是配置模型, 其度分布为 Poisson(lam) 截断到 k >= 2,
    lam = c*rho. 截断后 peel 是幂等的, 故 peel 一步即回到自身.
    """
    ac = analytic_core(c)
    pi = pois(ac["lam"], K)
    pi[0] = pi[1] = 0.0
    mu, _, _ = peel(pi, K)
    mu[0] = mu[1] = 0.0
    return mu


def _drift_G(mu, idx):
    """G_k = k*mu_k - (k+1)*mu_{k+1}. ODE 的漂移项由它驱动."""
    G = idx * mu
    G[:-1] -= idx[1:] * mu[1:]
    return G


def _pick_J(mu, policy, floor):
    """按调度 policy 选出本步被删的核度类 J; 无被占据度类时返回 None.

    policy='top' 与原先硬编码的 `nz = nonzero(mu[2:] > floor); J = nz[-1] + 2`
    逐位一致 (调度比较与本函数均下沉自 research/bounds/upper_fluid_ode.py).
    """
    nz = np.nonzero(mu[2:] > floor)[0]
    if len(nz) == 0:
        return None
    k = nz + 2
    if policy == "top":
        return int(k[-1])
    if policy == "bottom":
        return int(k[0])
    if policy == "mid":
        return int(k[len(k) // 2])
    if policy == "second":
        return int(k[-2]) if len(k) >= 2 else int(k[-1])
    raise ValueError(f"_pick_J: unknown policy {policy!r}")


def u_fluid(c, K=KMAX, rel=1e-4, tol=1e-14, floor=1e-14, dt0=1.0,
            max_steps=5_000_000, policy="top"):
    """定理 D** 的连续流体上界 u_inf(c): 每步删当前最高核度顶点, 每步免费剥叶.

    **控制方程** (本模块新增的核心内容). 记 S = sum_k k mu_k, M = sum_k mu_k,
    beta = 2 mu_2 / S, J = 当前被删的度类. 一步 (删质量 dt + 重连 + 剥叶) 的
    一阶展开为

        d mu_k / dt = -1[k=J] - (J / (S (1-beta))) * (k mu_k - (k+1) mu_{k+1})
        dM / dt     = -(1 + J beta / (1 - beta))

    推导要点: (i) 二项稀疏因子 z = A/S = 1 - J dt/S, 且 sum_k k D_k = -2J (被删
    顶点的 J dt 个 stub 与保留顶点损失的同量 stub 一起退出配对); (ii) 剥叶级联
    eta 满足 eta = sum_k (k raw_k/S') eta^{k-1}, 一阶解出 e = J beta/(S(1-beta));
    (iii) 两项合并后 J/S + e = J/(S(1-beta)).

    每删 1 个顶点核质量下降 1 + J beta/(1-beta) —— 1 个直接删除 + J beta/(1-beta)
    个级联剥离. 该效率随 J 单调增 (beta 只依赖状态), 故**删当前最高核度**在流体
    极限下最优; 调度层面的最优性已用 ode_policy 对 top/second/mid/bottom 四族
    数值检验 (top 最优, 见 logs/runs/upper_fluid_ode.txt).

    **两个实现陷阱 (都实际踩过, 勿回退):**
    1. `floor` 不可去掉. Poisson 尾在 k 接近 KMAX 处的浮点噪声 (~1e-300) 会把
       "当前最高核度 J" 污染成 J~200, 而 J 出现在漂移强度 J/(S(1-beta)) 中,
       会被放大成错误动力学 (实测 c=1.5 处使导数核对误差达 31%).
    2. `rel` 是**相对步长**, 越小步长越小. dt = min(dt0, dt_sw, rel*M/|dM/dt|);
       误设 rel=1e-9 会让步长变 1e-10 而需 1e9 步. dt0 应设为不生效的上限,
       由 rel 主导步长才有一阶收敛 (实测差值比 0.50 对应 rel 比 0.50).

    `policy` 选择每步删除哪个核度类 ('top' / 'second' / 'mid' / 'bottom').
    默认 'top' (定理 D** 的上界); 其余仅供调度最优性的数值检验
    (见 research/bounds/upper_fluid_ode.py 的历史留档与 3.5 节的四族比较).

    返回 (cost, 信息字典).
    """
    idx = np.arange(K + 1, dtype=float)
    mu = core_profile(c, K)
    mu[mu < floor] = 0.0
    M = float(mu.sum())
    cost = 0.0
    steps = 0
    crit = None
    for _ in range(max_steps):
        if M <= tol:
            break
        S = float(np.dot(idx, mu))
        if S <= 1e-300:
            break
        beta = 2.0 * mu[2] / S
        if beta >= 1.0 - 1e-12:
            # 自组织临界: 核已被磨到近似全度 2 (纯环), 级联发散,
            # 剩余核在下一个无穷小删除中整体崩塌, 不再产生代价.
            crit = dict(cost=cost, M=M, beta=beta)
            break
        J = _pick_J(mu, policy, floor)
        if J is None:
            break
        rate = J / (S * (1.0 - beta))
        dmu = -rate * _drift_G(mu, idx)
        dmu[J] -= 1.0
        dmu[:2] = 0.0
        dM = -(1.0 + J * beta / (1.0 - beta))
        dt_sw = mu[J] / (-dmu[J]) if dmu[J] < 0 else np.inf
        dt_rel = rel * M / (-dM) if dM < 0 else np.inf
        dt = min(dt0, dt_sw, dt_rel)
        if not np.isfinite(dt) or dt <= 0:
            break
        mu += dt * dmu
        mu[:2] = 0.0
        mu[mu < floor] = 0.0
        mu[mu < 0] = 0.0
        cost += dt
        steps += 1
        M = float(mu.sum())
    return cost, dict(steps=steps, M_final=M, critical=crit)


def u_fluid_extrap(c, rels=(2e-4, 1e-4), policy="top", **kw):
    """u_inf(c) 的一阶 Richardson 外推 (步长比 0.5).

    v(rel) 对 rel 是一阶收敛 (实测差值比 0.50/0.50/0.33 对应 rel 比
    0.50/0.50/0.40), 故 v_inf = v2 + (v2 - v1) 其中 v2 对应更小的 rel.
    三条独立路径 (本函数 / dt0 主导的 ODE / 有限 eps 离散模拟) 在 c=3,8 处
    一致到 3e-6 相对量.
    """
    v1, _ = u_fluid(c, rel=rels[0], policy=policy, **kw)
    v2, _ = u_fluid(c, rel=rels[1], policy=policy, **kw)
    return v2 + (v2 - v1)


# ----------------------------------------------------------------------------
# 变体: 无中间剥叶的迭代删除 (不需要核递归输入 (F2'))
# ----------------------------------------------------------------------------

def multi_nopeel(c, K=KMAX, delta=1e-12):
    """每轮只删当前最高度类, 残余度数剖面是上一轮的普通二项稀疏
    (线性 + Azuma 可控), 剥叶全部推迟到末步由次临界判据吸收.

    返回 (cost, J_next, nu_final, steps).
    """
    mu = pois(c, K).copy()
    j = np.arange(K + 1, dtype=float)
    cost = 0.0
    steps = []
    jtop = K
    while jtop > 1 and float(mu[jtop:].sum()) < 1e-15:
        jtop -= 1
    for J in range(jtop, 1, -1):
        dbar = float(np.dot(j, mu))
        if dbar <= 1e-15:
            break
        nu = float(np.dot(j * (j - 1), mu)) / dbar
        if nu < 1.0 - delta:
            return cost, J, nu, steps
        del_mass = float(mu[J:].sum())
        s = np.ones(K + 1)
        s[J:] = 0.0
        A = float(np.dot(j, mu * s))
        cost += del_mass
        if A <= 0:
            return cost, J, 0.0, steps
        Z = A / dbar
        mu = (mu * s) @ binom_rows(K, Z)
        steps.append((J, del_mass, Z, nu))
    dbar = float(np.dot(j, mu))
    nu = float(np.dot(j * (j - 1), mu)) / dbar if dbar > 0 else 0.0
    return cost, None, nu, steps


def multi_nopeel_frac(c, K=KMAX, delta=1e-12):
    """同 multi_nopeel, 但末轮阈值类只删所需分数. 返回标量代价."""
    mu = pois(c, K).copy()
    j = np.arange(K + 1, dtype=float)
    cost = 0.0
    jtop = K
    while jtop > 1 and float(mu[jtop:].sum()) < 1e-15:
        jtop -= 1
    for J in range(jtop, 1, -1):
        dbar = float(np.dot(j, mu))
        if dbar <= 1e-15:
            return cost
        nu = float(np.dot(j * (j - 1), mu)) / dbar
        if nu < 1.0 - delta:
            return cost

        def nu_after(th):
            s = np.ones(K + 1)
            s[J + 1:] = 0.0
            s[J] = 1.0 - th
            A = float(np.dot(j, mu * s))
            if A <= 0:
                return 0.0
            m2 = (mu * s) @ binom_rows(K, A / dbar)
            d2 = float(np.dot(j, m2))
            return float(np.dot(j * (j - 1), m2)) / d2 if d2 > 0 else 0.0

        if nu_after(1.0) < 1.0 - delta:
            th = solve_monotone(lambda t: nu_after(t) - (1.0 - delta), 0.0, 1.0)
            cost += float(mu[J + 1:].sum()) + th * float(mu[J])
            return cost
        cost += float(mu[J:].sum())
        s = np.ones(K + 1)
        s[J:] = 0.0
        A = float(np.dot(j, mu * s))
        if A <= 0:
            return cost
        mu = (mu * s) @ binom_rows(K, A / dbar)
    return cost


# ----------------------------------------------------------------------------
# 小 c 的核构造界
# ----------------------------------------------------------------------------

def new_bound(c, K=KMAX):
    """删核度 >= 4 后, 在压缩的三次剩余图上用极大诱导树引理
    (FVS <= (n + 2 kappa)/3). 全部按原始 n 计. 返回 (u, 细节字典)."""
    ac = analytic_core(c)
    q = pois(ac["lam"], K)
    q3 = q[3]
    qge4 = float(q[4:].sum())
    S4 = float(np.dot(np.arange(K + 1, dtype=float), np.where(
        np.arange(K + 1) >= 4, q, 0.0)))     # sum_{d>=4} d q_d
    # 紧的分量计数: kappa <= 1 + sum_H (d-1)
    u = q3 / 3 + qge4 / 3 + 2 * S4 / 3
    return u, dict(lam=ac["lam"], q2=q[2], q3=q3, qge4=qge4, S4=S4)


# ----------------------------------------------------------------------------
# 汇总: 双侧界
# ----------------------------------------------------------------------------

def bounds(c, K=KMAX, include_fluid=False):
    """一个 c 处的全部常数. 返回字典, 键与手稿记号一致.

    `include_fluid=False` 为默认, 因为 u_fluid 要积分 ODE (c=8 处 rel=1e-4
    约 2 秒), 默认计入会显著拖慢常数表的批量调用. 需要定理 D** 的上界时
    显式打开, 或调用 u_fluid_extrap(c).
    """
    ps = psi_const(c, K)
    one_minus_alpha = 1 - alpha_star(c)
    rc = r_const(c, K)
    u1, J1, th1 = u_oneshot_G(c, K)
    ustar, Js, ths = multi_round(c, K)
    u2 = multi_nopeel_frac(c, K)
    lower = max(ps, one_minus_alpha)
    upper = min(1.0, rc, u1, ustar, u2 if u2 is not None else 1.0)
    out = dict(c=c, Psi=ps, one_minus_alpha=one_minus_alpha, r=rc,
               u_oneshot=u1, J_oneshot=J1, theta_oneshot=th1,
               u_star=ustar, J_star=Js, theta_star=ths,
               u_nopeel=u2, lower=lower, upper=upper,
               width=(upper / lower if lower > 0 else float("inf")))
    if include_fluid:
        uf = u_fluid_extrap(c)
        out["u_fluid"] = uf
        out["upper"] = min(upper, uf)
        out["width"] = (out["upper"] / lower if lower > 0 else float("inf"))
    return out
