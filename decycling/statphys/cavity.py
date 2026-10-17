# -*- coding: utf-8 -*-
"""Zhou (2013) 自旋玻璃去环模型的 RS / 能量型 1RSB 空腔法（待办 a1）。

模型（arXiv:1307.6948；状态语义已逐例核对，见 research/statphys/cavity_rs_energy*）：
  顶点状态 A_i ∈ {0} ∪ {i} ∪ ∂i（空 / 根 / 父指针）。
  合法组态 ⇔ 占据子图的每个连通分量为树或单环分量（伪森林）。
  能量 E = #空点；Z(β) = Σ_A e^{−βE} ∏_ij C_ij(A_i, A_j)。
  注意 E 是**伪森林**模型能量：E_0 ≤ φ（模型允许单环分量）。

BP 空腔消息 (q0, qR, qX)（qX = Σ_l q^l，l ∈ ∂i∖j；语义：空 / 根 / 指向他处）：
  w(0) = e^{−β};   w(R) = ∏_k Q_k;   w(l) = (1−q0_l) ∏_{k≠l} Q_k;   Q_k := q0_k + qR_k。
  【关键性质】更新只用到输入的 (q0, qR) —— 消息动力学在 (γ, ρ) 上闭合；
  η 仅是能量公式的输出簿记（能量型量实际也不需要它）。

min-sum 场（β→∞；q0=e^{−βγ}, qR=e^{−βρ}, qX=e^{−βη}）：
  m_k = min(γ_k, ρ_k);  M = Σ_k m_k;  m* = max{m_k : γ_k > 0}（若无则 M=0）
  W = min(1, M, M−m*);   γ' = 1−W;   ρ' = M−W;   η' = (M−m*)−W
  与论文打印式等价（打印式的 min{min(ρ_l,η_l)−m_l} = −m*，由结构性质
  γ>0 ⟹ min(ρ,η)=0 保证），但避开了 η=∞ 的边界情形。

Bethe 能量（归一化经小图暴力枚举验证，见 validate_against_bruteforce）：
  f̂_i  = min(1, M_i, M_i − m*_i)          （d 个输入，d = 顶点度）
  f̂_ij = min(γ_i+γ_j, [γ_i>0]·m_j, [γ_j>0]·m_i)
  e = ⟨f̂_i⟩ − (c/2)·⟨f̂_ij⟩（ER）；正则图将 c/2 换为 d/2。

能量型 1RSB（SP(y) 种群动力学，重加权 e^{yγ'}）：
  g(y) = −(1/y)·[ln⟨e^{−yf̂_i}⟩ − (c/2)·ln⟨e^{−yf̂_ij}⟩]
  f(y) = ⟨f̂_i e^{−yf̂_i}⟩/⟨e^{−yf̂_i}⟩ − (c/2)·⟨f̂_ij e^{−yf̂_ij}⟩/⟨e^{−yf̂_ij}⟩
  Σ^e(y) = y·(f − g)；θ(c) = f(y*)，其中 Σ^e(y*) = 0；y=0 退化为 RS 能量。
"""
import numpy as np

__all__ = [
    "ms_update", "fhat_vertex", "fhat_edge",
    "brute_force_Z_E0", "bp_tree_bethe_Z", "minsum_tree_energy",
    "popdyn", "scan_model", "validate_against_bruteforce",
    "bp_update", "bp_popdyn", "bp_measure", "bp_edge_measure",
    "rs_entropy_scan",
]


# ---------------------------------------------------------------------------
# 种群动力学核心（向量化；段按 np.repeat(arange, k) 生成，天然有序，
# 用 reduceat 做段和/段最大，零长度段用掩码处理）
# ---------------------------------------------------------------------------

def _draw_inputs(rng, npop, k):
    """按段长数组 k 抽输入下标。返回 (flat, starts)。"""
    k = np.asarray(k, dtype=np.int64)
    T = int(k.sum())
    starts = np.zeros(k.size, dtype=np.int64)
    if k.size > 1:
        np.cumsum(k[:-1], out=starts[1:])
    flat = rng.integers(0, npop, T)
    return flat, starts


def _seg_reduce(vals, k, starts, N, op="sum"):
    """对有序段做 sum/max；零长度段输出 0（本模块中该情形 M=0 恒成立）。"""
    out = np.zeros(N)
    nz = np.flatnonzero(k)
    if nz.size:
        st = starts[nz]
        red = (np.add.reduceat(vals, st) if op == "sum"
               else np.maximum.reduceat(vals, st))
        out[nz] = red
    return out


def ms_update(flat, k, starts, gam, rho, N):
    """min-sum 消息更新。返回 (γ', ρ', η')，长度 N。"""
    g_in, r_in = gam[flat], rho[flat]
    m = np.minimum(g_in, r_in)
    M = _seg_reduce(m, k, starts, N, "sum")
    mm = np.where(g_in > 0.0, m, -1.0)          # m ≥ 0，故 −1 可作哨兵
    mstar = np.maximum(_seg_reduce(mm, k, starts, N, "max"), 0.0)
    W = np.minimum(np.minimum(1.0, M), M - mstar)
    np.maximum(W, 0.0, out=W)
    return 1.0 - W, M - W, (M - mstar) - W


def fhat_vertex(flat, k, starts, gam, rho, N):
    """顶点 min-sum 能量贡献 f̂_i = min(1, M, M−m*)。"""
    g_in, r_in = gam[flat], rho[flat]
    m = np.minimum(g_in, r_in)
    M = _seg_reduce(m, k, starts, N, "sum")
    mm = np.where(g_in > 0.0, m, -1.0)
    mstar = np.maximum(_seg_reduce(mm, k, starts, N, "max"), 0.0)
    W = np.minimum(np.minimum(1.0, M), M - mstar)
    return np.maximum(W, 0.0)


def fhat_edge(gi, ri, gj, rj):
    """边 min-sum 能量贡献。"""
    mi = np.minimum(gi, ri)
    mj = np.minimum(gj, rj)
    b = np.where(gi > 0.0, mj, np.inf)
    c = np.where(gj > 0.0, mi, np.inf)
    return np.minimum(gi + gj, np.minimum(b, c))


# ---------------------------------------------------------------------------
# 小图暴力枚举与单实例 BP / min-sum（验证用）
# ---------------------------------------------------------------------------

EMPTY = -2   # 状态编码：EMPTY = 空，-1 = 根，j ≥ 0 = 指向顶点 j


def _edge_ok(Ai, Aj, i, j):
    """边因子 C_ij（Zhou 2013 eq:Cij 的逐例展开）。"""
    EM = EMPTY
    if Ai == EM and Aj == EM:
        return True
    if Ai == EM and Aj != EM and Aj != i:
        return True
    if Aj == EM and Ai != EM and Ai != j:
        return True
    if Ai == j and Aj != EM and Aj != i:
        return True
    if Aj == i and Ai != EM and Ai != j:
        return True
    return False


def brute_force_Z_E0(adj, beta=None):
    """枚举全部组态：返回 (Z(β), E_0)。adj 为邻接表（无向、简单图）。"""
    n = len(adj)
    states = [[EMPTY, -1] + list(adj[i]) for i in range(n)]
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    Z = 0.0
    E0 = n
    idx = [0] * n
    A = [0] * n
    while True:
        for i in range(n):
            A[i] = states[i][idx[i]]
        legal = all(_edge_ok(A[i], A[j], i, j) for (i, j) in edges)
        if legal:
            e = sum(1 for v in A if v == EMPTY)
            E0 = min(E0, e)
            if beta is not None:
                Z += np.exp(-beta * e)
        # 进位
        p = n - 1
        while p >= 0:
            idx[p] += 1
            if idx[p] < len(states[p]):
                break
            idx[p] = 0
            p -= 1
        if p < 0:
            break
    return Z, E0


def brute_force_mean_energy(adj, beta):
    """树上（及任意小图）的精确 ⟨E⟩/n = Σ_A e·e^{−βE(A)} / (n·Z)。

    用作 e(β)=⟨q0_i⟩ 估计器的绝对校准点：树上 Bethe 边际精确，
    故 `bp_vertex_empty_prob` 的均值必须与本函数逐位吻合。
    """
    n = len(adj)
    states = [[EMPTY, -1] + list(adj[i]) for i in range(n)]
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    Z = 0.0
    WE = 0.0
    idx = [0] * n
    A = [0] * n
    while True:
        for i in range(n):
            A[i] = states[i][idx[i]]
        if all(_edge_ok(A[i], A[j], i, j) for (i, j) in edges):
            e = sum(1 for v in A if v == EMPTY)
            w = np.exp(-beta * e)
            Z += w
            WE += e * w
        p = n - 1
        while p >= 0:
            idx[p] += 1
            if idx[p] < len(states[p]):
                break
            idx[p] = 0
            p -= 1
        if p < 0:
            break
    return WE / (Z * n)


def bethe_vertex_empty(adj, beta, seed=0):
    """用收敛的 BP 消息算出每个顶点的 P(A_i=空)，返回其均值。

    与 `brute_force_mean_energy` 对照即检验 e(β)=⟨q0_i⟩ 的口径。
    """
    msg = _tree_msgs(adj, beta, seed=seed)
    n = len(adj)
    tot = 0.0
    for i in range(n):
        ins = adj[i]
        w0 = float(np.exp(-beta))
        if not ins:
            tot += w0 / (w0 + 1.0)
            continue
        Q = np.array([msg[(k, i)][0] + msg[(k, i)][1] for k in ins])
        prodQ = float(np.prod(Q))
        wR = prodQ
        wX = prodQ * float(sum((1.0 - msg[(l, i)][0]) / Q[t]
                               for t, l in enumerate(ins)))
        tot += w0 / (w0 + wR + wX)
    return tot / n


def _tree_msgs(adj, beta, iters=4000, tol=1e-13, seed=0):
    """树上迭代有限温度 BP 至收敛。返回 dict (i,j)->(q0,qR,qX)。"""
    rng = np.random.default_rng(seed)
    msg = {}
    for i in range(len(adj)):
        for j in adj[i]:
            a, b = rng.random(), rng.random()
            s = a + b + 1e-3
            msg[(i, j)] = (a / s, b / s, (1 - a - b) / s)

    def update(i, j):
        ins = [k for k in adj[i] if k != j]
        w0 = np.exp(-beta)
        if not ins:
            Z = w0 + 1.0
            return (w0 / Z, 1.0 / Z, 0.0)
        Q = np.array([msg[(k, i)][0] + msg[(k, i)][1] for k in ins])
        prodQ = float(np.prod(Q))
        wR = prodQ
        wX = prodQ * float(sum((1.0 - msg[(l, i)][0]) / Q[t]
                               for t, l in enumerate(ins)))
        Z = w0 + wR + wX
        return (w0 / Z, wR / Z, wX / Z)

    for _ in range(iters):
        diff = 0.0
        new = {}
        for key in msg:
            new[key] = update(*key)
        for key in msg:
            diff = max(diff, max(abs(new[key][t] - msg[key][t]) for t in range(3)))
        msg = new
        if diff < tol:
            break
    return msg


def bp_tree_bethe_Z(adj, beta, seed=0):
    """Bethe 配分函数 ∏z_i/∏z_ij（树上是精确的）。"""
    msg = _tree_msgs(adj, beta, seed=seed)
    n = len(adj)
    logZ = 0.0
    for i in range(n):
        ins = adj[i]
        Q = np.array([msg[(k, i)][0] + msg[(k, i)][1] for k in ins])
        prodQ = float(np.prod(Q))
        z = np.exp(-beta) + prodQ * (1.0 + float(sum(
            (1.0 - msg[(l, i)][0]) / Q[t] for t, l in enumerate(ins))))
        logZ += np.log(z)
    for i in range(n):
        for j in adj[i]:
            if i < j:
                qi, qj = msg[(i, j)], msg[(j, i)]
                zij = (qi[0] * qj[0]
                       + (1 - qi[0]) * (qj[0] + qj[1])
                       + (1 - qj[0]) * (qi[0] + qi[1]))
                logZ -= np.log(zij)
    return float(np.exp(logZ))


def minsum_tree(adj, iters=4000, tol=1e-12, seed=0):
    """树上迭代 min-sum 至不动点。返回 (γ, ρ, 能量 E = Σf̂_i − Σf̂_ij, 收敛信息)。

    注意：树本身无环，E_0(树) = 0，本函数主要验证能量公式的抵消与
    min-sum 与大 β BP 场的一致性。
    """
    rng = np.random.default_rng(seed)
    msg = {}
    for i in range(len(adj)):
        for j in adj[i]:
            msg[(i, j)] = (rng.random(), rng.random() * 2.0)

    def update(i, j):
        ins = [k for k in adj[i] if k != j]
        if not ins:
            # M=0 → W=0
            return (1.0, 0.0)
        m = np.array([min(msg[(k, i)][0], msg[(k, i)][1]) for k in ins])
        M = float(m.sum())
        cand = [m[t] for t, k in enumerate(ins) if msg[(k, i)][0] > 0.0]
        mstar = max(cand) if cand else 0.0
        W = min(1.0, M, M - mstar)
        return (1.0 - W, M - W)

    for _ in range(iters):
        diff = 0.0
        new = {key: update(*key) for key in msg}
        for key in msg:
            diff = max(diff, abs(new[key][0] - msg[key][0]),
                       abs(new[key][1] - msg[key][1]))
        msg = new
        if diff < tol:
            break
    n = len(adj)
    E = 0.0
    for i in range(n):
        m = np.array([min(msg[(k, i)][0], msg[(k, i)][1]) for k in adj[i]])
        M = float(m.sum())
        cand = [m[t] for t, k in enumerate(adj[i]) if msg[(k, i)][0] > 0.0]
        mstar = max(cand) if cand else 0.0
        E += min(1.0, M, M - mstar)
    for i in range(n):
        for j in adj[i]:
            if i < j:
                gi, ri = msg[(i, j)]
                gj, rj = msg[(j, i)]
                mi, mj = min(gi, ri), min(gj, rj)
                terms = [gi + gj]
                if gi > 0:
                    terms.append(mj)
                if gj > 0:
                    terms.append(mi)
                E -= min(terms)
    return msg, float(E)


def validate_against_bruteforce(verbose=True):
    """全套小图验证：Bethe Z、min-sum 坍缩、树能量抵消。"""
    trees = {
        "path4": [[1], [0, 2], [1, 3], [2]],
        "path6": [[1], [0, 2], [1, 3], [2, 4], [3, 5], [4]],
        "star5": [[1, 2, 3, 4, 5], [0], [0], [0], [0], [0]],
        "tree9": [[1, 2], [0, 3, 4], [0, 5, 6], [1, 7], [1, 8], [2], [2], [3], [4]],
    }
    rows = []
    ok = True
    for name, adj in trees.items():
        _, E0 = brute_force_Z_E0(adj, beta=1.0)
        assert E0 == 0, (name, E0)
        for beta in (0.7, 1.5, 3.0):
            Zb, _ = brute_force_Z_E0(adj, beta=beta)
            for seed in (0, 1):
                Zbethe = bp_tree_bethe_Z(adj, beta, seed=seed)
                rel = abs(Zbethe - Zb) / Zb
                rows.append((name, beta, seed, Zb, Zbethe, rel))
                ok &= rel < 1e-9
        msg, E = minsum_tree(adj)
        ok &= abs(E) < 1e-9
        rows.append((name, "minsum", "-", E0, E, abs(E)))
        # min-sum 场 = 大 β BP 场
        beta = 12.0
        m = _tree_msgs(adj, beta, seed=0)
        for key, (g, r) in msg.items():
            q = m[key]
            gb = -np.log(max(q[0], 1e-300)) / beta
            rb = -np.log(max(q[1], 1e-300)) / beta
            rows.append((name + " fields", key, "", (gb, rb), (g, r),
                         max(abs(gb - g), abs(rb - r))))
    if verbose:
        for r in rows:
            print(r)
        print("ALL OK" if ok else "MISMATCH!")
    return ok, rows


# ---------------------------------------------------------------------------
# 有限温度 BP 种群动力学（Zhou 2013 的 ER 口径：x=β 加权 + 熵非负截断）
# ---------------------------------------------------------------------------

_Q_FLOOR = 1e-250   # Q = q0+qR 的下限（防 log(0)；引入的相对误差 ≤1e-250）


def _bp_terms(flat, k, starts, q0, qR, N, beta):
    """一次 BP 更新的三个未归一化权重（向量化，段按 k 划分）。

    w(0)=e^{−β};  w(R)=∏_k Q_k;  w(X)=w(R)·Σ_l (1−q0_l)/Q_l, Q=q0+qR。
    返回 (w0, wR, wX)。
    """
    Q = np.maximum(q0[flat] + qR[flat], _Q_FLOOR)
    logQ = np.log(Q)
    w0 = np.exp(-beta)
    wR = np.exp(_seg_reduce(logQ, k, starts, N, "sum"))
    ratio = (1.0 - q0[flat]) / Q
    wX = wR * _seg_reduce(ratio, k, starts, N, "sum")
    return w0, wR, wX


def bp_update(flat, k, starts, q0, qR, N, beta):
    """有限 β BP 消息更新（3 态消息；只跟踪 (q0, qR)，qX=1−q0−qR）。"""
    w0, wR, wX = _bp_terms(flat, k, starts, q0, qR, N, beta)
    Z = w0 + wR + wX
    Z = np.maximum(Z, 1e-300)
    return w0 / Z, wR / Z


def bp_measure(flat, k, starts, q0, qR, N, beta):
    """每顶点 Bethe 自由熵 ln z_i（d 个输入，d 为完整度数分布抽样）。"""
    w0, wR, wX = _bp_terms(flat, k, starts, q0, qR, N, beta)
    return np.log(np.maximum(w0 + wR + wX, 1e-300))


def bp_vertex_empty_prob(flat, k, starts, q0, qR, N, beta):
    """每顶点的 P(A_i = 空)，即能量的**精确** Bethe 估计。

    ## 为什么这是 e(β) 的正确估计（第 7 轮的关键修正）

    能量算符就是 $E=\\sum_i \\mathbf 1[A_i=\\text{空}]$，故热力学能量密度
    $e(\\beta)=\\langle E\\rangle/n=\\langle q^0_i\\rangle$，其中
    $q^0_i=w(0)/z_i=e^{-\\beta}/(w_0+w_R+w_X)$ 由**完整度数** d 个输入算出。

    等价地从自由能看：$\\Phi=\\langle\\ln z_i\\rangle-(c/2)\\langle\\ln z_{ij}\\rangle$
    中只有 $z_i$ 通过 $w(0)=e^{-\\beta}$ 显式依赖 $\\beta$，$z_{ij}$ 只依赖消息；
    而 Bethe 自由能在 BP 不动点对消息驻定，故
    $$e(\\beta)=-\\frac{\\mathrm d\\Phi}{\\mathrm d\\beta}
      =-\\Big\\langle\\frac{\\partial\\ln z_i}{\\partial\\beta}\\Big\\rangle
      =\\langle q^0_i\\rangle .$$

    **此前（第 4/6 轮）用 `np.gradient` 对 Φ 做有限差分求 e**，β 网格为
    (0.5,1,2,4,8,12,16) —— 在 Φ 陡降区间用间距 3 的中心差分，离散误差可达
    1e-1 量级，足以把 e 打到下界 ℓ(c) 以下而误判为"被证伪"。
    本估计器无离散误差，且**在树上精确**（由 test_cavity_tree_energy 保证）。
    """
    w0, wR, wX = _bp_terms(flat, k, starts, q0, qR, N, beta)
    return w0 / np.maximum(w0 + wR + wX, 1e-300)


def bp_edge_measure(q0a, qRa, q0b, qRb):
    """每边 Bethe 项 ln z_ij（论文 z_ij，已由树上暴力枚举验证）。"""
    zij = (q0a * q0b + (1.0 - q0a) * (q0b + qRb)
           + (1.0 - q0b) * (q0a + qRa))
    return np.log(np.maximum(zij, 1e-300))


# ---------------------------------------------------------------------------
# 单实例 loopy BP（第 9 轮下沉到核心库；修复槽位定向 bug）
# ---------------------------------------------------------------------------

def instance_bp_build(n, u, v):
    """由无向边列表 (u,v) 构建实例 BP 数据结构。

    返回 dict(n, src, dst, start, rev)：src/dst 为有向半边（按 src 排序的
    CSR，start 为段界），rev[p] 为反向半边 (dst[p]→src[p]) 的槽位。

    【第 9 轮关键修正】消息 (i→j) 的 BP 输入是"进入 i 的消息"
    {μ_{k→i} : k ∈ ∂i∖ j}，聚合必须按 **dst** 分组（见 instance_bp_run
    中的 np.add.at(T, dst, ·)）。第 4–8 轮 research/ 脚本的旧实现按 src
    分组：在消息非均匀时算的是另一个映射（排除项也错），树上与精确解
    逐消息偏差 ~16%，且在 |λ_相干|>1 时给出虚假的"周期-2 失稳"信号——
    第 4/7/8 轮所有"实例 BP 振荡/不收敛"观察均受该 bug 污染。
    本实现由 tests/test_decycling.py::test_cavity_instance_bp_on_trees
    与树精确解逐消息钉死（误差 < 1e-10）。
    """
    u = np.asarray(u, dtype=np.int64)
    v = np.asarray(v, dtype=np.int64)
    src = np.concatenate([u, v])
    dst = np.concatenate([v, u])
    o = np.argsort(src, kind="stable")
    src, dst = src[o], dst[o]
    start = np.searchsorted(src, np.arange(n + 1))
    key = src * n + dst
    key_r = dst * n + src
    o2 = np.argsort(key_r, kind="stable")
    rev = o2[np.searchsorted(key_r[o2], key)]
    assert np.all(key_r[rev] == key), "reverse slot mapping broken"
    return dict(n=n, src=src, dst=dst, start=start, rev=rev)


def instance_bp_run(g, beta, iters=5000, tol=1e-11, damp=0.5, seed=0,
                    init=None):
    """单实例 loopy BP。返回 (q0, qR, iters, diff, converged)。

    消息 (i→j) ← F({进入 i 的消息, 排除 j→i})；按 dst 聚合（修正点）。
    阻尼约定与 research/statphys/instance_bp_er.py（第 4 轮原实现）一致：
    damp=0 无阻尼；damp∈(0,1] 时
    q ← damp·new + (1−damp)·old，即 damp 是**新值**权重。
    对特征值 μ（可为负的翻转模），阻尼后乘数为 damp·μ+(1−damp)，
    收敛要求 damp < 2/(1+|μ|)（如 |μ_flip|=3.5 时需 damp ≲ 0.44）。
    注意：第 8/9 轮种群动力学脚本（已作废）中 "damp 是旧值权重" 的约定
    与本函数相反，混用时会得到错误的收敛预期。
    """
    n, src, dst, rev = g["n"], g["src"], g["dst"], g["rev"]
    ne = len(src)
    rng = np.random.default_rng(seed)
    if init is None:
        q0 = rng.uniform(0.05, 0.3, ne)
        qR = rng.uniform(0.0, 0.3, ne) * (1 - q0)
    else:
        q0, qR = init[0].copy(), init[1].copy()
    lnw0 = -float(beta)
    diff = np.inf
    for it in range(iters):
        Q = np.maximum(q0 + qR, 1e-300)
        lnQ = np.log(Q)
        r = (1.0 - q0) / Q
        Tin = np.zeros(n)
        Rin = np.zeros(n)
        np.add.at(Tin, dst, lnQ)      # 进入 i 的消息和（修正点：按 dst）
        np.add.at(Rin, dst, r)
        lnwR = Tin[src] - lnQ[rev]
        Rw = np.maximum(Rin[src] - r[rev], 0.0)
        lnwX = np.where(Rw > 0, lnwR + np.log(np.maximum(Rw, 1e-300)),
                        -np.inf)
        mx = np.maximum(np.maximum(lnw0, lnwR), lnwX)
        lse = mx + np.log(np.exp(lnw0 - mx) + np.exp(lnwR - mx)
                          + np.exp(lnwX - mx))
        n0 = np.exp(lnw0 - lse)
        nR = np.exp(lnwR - lse)
        if damp > 0:
            n0 = damp * n0 + (1 - damp) * q0
            nR = damp * nR + (1 - damp) * qR
        diff = max(float(np.abs(n0 - q0).max()),
                   float(np.abs(nR - qR).max()))
        q0, qR = n0, nR
        if diff < tol:
            return q0, qR, it + 1, diff, True
    return q0, qR, iters, diff, False


def instance_bp_measure(g, q0, qR, beta, edgefac):
    """实例上的 (e, Φ, s, ρ)：e=⟨w0/z_i⟩，Φ=⟨ln z_i⟩−edgefac·⟨ln z_ij⟩。

    z_i 用**进入** i 的全部消息（dst 聚合）；z_ij 用互为反向的两个消息。
    edgefac = c/2（ER）或 d/2（正则）。
    """
    n, src, dst, rev = g["n"], g["src"], g["dst"], g["rev"]
    w0 = np.exp(-beta)
    Q = np.maximum(q0 + qR, 1e-300)
    lnQ = np.log(Q)
    r = (1.0 - q0) / Q
    Tin = np.zeros(n)
    Rin = np.zeros(n)
    np.add.at(Tin, dst, lnQ)
    np.add.at(Rin, dst, r)
    has = (g["start"][1:] > g["start"][:-1])
    zi = np.where(has, w0 + np.exp(Tin) * (1.0 + Rin), w0 + 1.0)
    zi = np.maximum(zi, 1e-300)
    e = float((w0 / zi).mean())
    rep = np.flatnonzero(src < dst)          # 每条无向边一个代表
    zij = (q0[rep] * q0[rev[rep]]
           + (1.0 - q0[rep]) * (q0[rev[rep]] + qR[rev[rep]])
           + (1.0 - q0[rev[rep]]) * (q0[rep] + qR[rep]))
    lnzij = float(np.log(np.maximum(zij, 1e-300)).mean())
    phi = float(np.log(zi).mean()) - edgefac * lnzij
    return dict(e=e, phi=phi, s=phi + beta * e, rho=1.0 - e)


def bp_popdyn(model, beta, N=131072, relax=300, meas=100, seed=0, init=None):
    """有限 β RS 种群动力学。返回 dict(phi=Φ(β), e, s, q0, qR, 诊断量)。

    Φ = ⟨ln z_i⟩ − (c/2)⟨ln z_ij⟩（每顶点 Bethe 自由熵，树上精确）。
    e = ⟨q0_i⟩ 为**精确**能量密度（见 bp_vertex_empty_prob 的 docstring；
    不对 Φ 做有限差分）；s = Φ + β·e 为熵密度。
    """
    rng = np.random.default_rng(seed)
    cfg = _model_cfg(model)
    if init is None:
        q0 = rng.uniform(0.2, 0.8, N)
        qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
    else:
        q0, qR = init[0].copy(), init[1].copy()

    def sweep():
        nonlocal q0, qR
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = _draw_inputs(rng, N, k)
        n0, nR = bp_update(flat, k, starts, q0, qR, N, beta)
        q0, qR = n0, nR

    for _ in range(relax):
        sweep()

    M = 65536
    phi_v = phi_e = e_v = 0.0
    for _ in range(meas):
        sweep()
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = _draw_inputs(rng, N, dv)
        w0, wR, wX = _bp_terms(flat, dv, starts, q0, qR, M, beta)
        phi_v += float(np.log(np.maximum(w0 + wR + wX, 1e-300)).mean())
        e_v += float((w0 / np.maximum(w0 + wR + wX, 1e-300)).mean())
        i1 = rng.integers(0, N, M)
        i2 = rng.integers(0, N, M)
        phi_e += float(bp_edge_measure(q0[i1], qR[i1], q0[i2], qR[i2]).mean())
    phi = phi_v / meas - cfg["edgefac"] * phi_e / meas
    e = e_v / meas
    return dict(phi=phi, e=e, s=phi + beta * e, q0=q0, qR=qR, beta=beta,
                label=cfg["label"], edgefac=cfg["edgefac"], N=N, meas=meas)


def popdyn_rs(model, beta, N=65536, relax=400, meas=60, seed=0, dkeep=0.0,
              init=None, trace=16, adapt=True, ring_alt=0.6, ring_amp=1e-3):
    """有限 β RS 种群动力学（**分布级**阻尼 + 周期-2 环探测 + 自适应加阻尼）。

    ## 口径（第十六轮审计确立，为 RS 支的唯一正确实现）
    第 8/9 轮的"阻尼"是逐指标线性混合 q ← (1-d)f(q') + d·q_old：两个加项
    独立随机，种群方差每轮乘 ((1-d)²+d²)，数百轮后塌缩为点质量（任何映射
    的平庸不动点），能量被系统性压低并制造虚假熵危机与虚假稳定。**禁止**
    对 RS 支使用逐指标混合；正确语义为分布演化 P ← (1-d)·T[P] + d·P：
    每轮保留 d·N 个旧粒子原值，其余由当前种群重新生成，特征模乘数
    (1-d)μ+d，翻转模（μ<0）在 d > (|μ|-1)/(|μ|+1) 时被抑制。

    无阻尼种群在 β>β_flip 骑确定性周期-2 翻转环，**环均值 ≠ 不动点**
    （c=10 β=2.5 处偏低 0.054）。`adapt=True`（默认）时：先无阻尼测量并
    探测环（相邻轮 e 差分交替率 > ring_alt 且半振幅 > ring_amp），显著则
    自动按 dkeep ∈ (0.5, 0.65, 0.8) 逐级加阻尼复算，直至环被压到
    ring_amp 以下或阻尼用尽（此时在返回值中标记 ring_free=False，
    调用方必须自行裁决，不得把环均值当不动点）。

    返回 dict: phi, e, s(=phi+βe), spread(末态 q0 标准差), ring(末次测量
    的环诊断: amp/alternation), dkeep(实际使用的阻尼), damped, ring_free,
    q0, qR, beta, N。
    """
    def run_once(dk):
        rng = np.random.default_rng(seed)
        cfg = _model_cfg(model)
        if init is None:
            q0 = rng.uniform(0.2, 0.8, N)
            qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
        else:
            q0, qR = init[0].copy(), init[1].copy()

        def sweep(d):
            nonlocal q0, qR
            k = cfg["kfun"](N, rng).astype(np.int64)
            flat, starts = _draw_inputs(rng, N, k)
            n0, nR = bp_update(flat, k, starts, q0, qR, N, beta)
            if d > 0.0:
                keep = rng.random(N) < d
                n0 = np.where(keep, q0, n0)
                nR = np.where(keep, qR, nR)
            q0, qR = n0, nR

        for _ in range(relax):
            sweep(dk)
        M = 65536
        phi_v = phi_e = e_v = 0.0
        tr = []
        for _ in range(meas):
            sweep(dk)
            dv = cfg["dfun"](M, rng).astype(np.int64)
            flat, starts = _draw_inputs(rng, N, dv)
            w0, wR, wX = _bp_terms(flat, dv, starts, q0, qR, M, beta)
            z = np.maximum(w0 + wR + wX, 1e-300)
            phi_v += float(np.log(z).mean())
            ev = float((w0 / z).mean())
            e_v += ev
            tr.append(ev)
            i1 = rng.integers(0, N, M)
            i2 = rng.integers(0, N, M)
            phi_e += float(bp_edge_measure(q0[i1], qR[i1], q0[i2],
                                           qR[i2]).mean())
        phi = phi_v / meas - cfg["edgefac"] * phi_e / meas
        e = e_v / meas
        t = np.asarray(tr, dtype=float)
        dd = np.diff(t)
        ring = dict(amp=0.5 * float(np.abs(dd).mean()) if dd.size else 0.0,
                    alternation=float(np.mean(np.sign(dd[:-1]) *
                                              np.sign(dd[1:]) < 0))
                    if dd.size > 1 else 0.0)
        return dict(phi=phi, e=e, s=phi + beta * e, spread=float(q0.std()),
                    ring=ring, dkeep=dk, q0=q0, qR=qR, beta=beta, N=N)

    r = run_once(dkeep)
    damped = dkeep > 0.0
    if adapt and dkeep == 0.0 and r["ring"]["alternation"] > ring_alt \
            and r["ring"]["amp"] > ring_amp:
        saved_init = init
        for dk in (0.5, 0.65, 0.8):
            init = (r["q0"], r["qR"])   # 热启动：从上一阻尼级末态出发
            r1 = run_once(dk)
            if r1["ring"]["amp"] < r["ring"]["amp"] or \
                    r1["ring"]["alternation"] <= ring_alt:
                r = r1
                damped = True
                if r["ring"]["amp"] <= ring_amp:
                    break
        init = saved_init
    r["damped"] = bool(damped or r["dkeep"] > 0.0)
    r["ring_free"] = bool(r["ring"]["amp"] <= ring_amp)
    return r


def rs_entropy_scan(model, betas=None, N=131072, relax=300, meas=100, seed=0,
                    anneal=True):
    """Zhou-2013 ER 口径：退火扫描 β，熵截断 s(ρ₀)=0 → θ_RS = 1−ρ₀ = e*。

    e(β) = ⟨q0_i⟩，**精确**能量密度（见 bp_vertex_empty_prob）；
    s = Φ + β·e；ρ = 1 − e。

    ## 第 7 轮的两处修正
    1. e 由精确估计器给出，不再对 Φ 做有限差分。原实现的 β 网格
       (0.5,1,2,4,8,12,16) 上 Φ 陡降，间距 3 的中心差分离散误差 ~1e-1，
       足以把 e 压到已证下界 ℓ(c) 以下，制造"RS 支被证伪"的假象。
    2. `anneal=True`（默认）沿用逐 β 退火（用上一个 β 的消息初始化）以跟踪
       同一条 RS 支；`anneal=False` 每个 β 独立冷启动，用于检验支的唯一性 /
       退火是否把种群锁在亚稳支上。

    返回 dict(rows=[(β, Φ, e, s, ρ)], theta, beta_star)。
    """
    if betas is None:
        betas = np.round(np.arange(0.5, 24.01, 0.5), 4)
    rows = []
    init = None
    for b in betas:
        r = bp_popdyn(model, float(b), N=N, relax=relax, meas=meas,
                      seed=seed, init=init)
        if anneal:
            init = (r["q0"], r["qR"])
        rows.append([float(b), r["phi"], r["e"], r["s"]])
    betas = np.array([r[0] for r in rows])
    phis = np.array([r[1] for r in rows])
    e = np.array([r[2] for r in rows])
    s = np.array([r[3] for r in rows])
    rho = 1.0 - e
    theta, beta_star = None, None
    for t in range(1, len(betas)):
        if s[t - 1] > 0 >= s[t]:
            # 线性插值 s=0
            w = s[t - 1] / (s[t - 1] - s[t])
            beta_star = betas[t - 1] + w * (betas[t] - betas[t - 1])
            theta = e[t - 1] + w * (e[t] - e[t - 1])
            break
    return dict(rows=[(float(b), float(p), float(ee), float(ss), float(rr))
                      for b, p, ee, ss, rr in zip(betas, phis, e, s, rho)],
                theta=theta, beta_star=beta_star, label=str(model), N=N,
                anneal=anneal)

def _model_cfg(model):
    typ = model[0]
    if typ == "er":
        c = model[1]
        return dict(kfun=lambda s, rng: rng.poisson(c, s),   # 空腔剩余度
                    dfun=lambda s, rng: rng.poisson(c, s),   # 顶点度
                    edgefac=c / 2.0, label=f"ER c={c}")
    d = model[1]
    return dict(kfun=lambda s, rng: np.full(s, d - 1),
                dfun=lambda s, rng: np.full(s, d),
                edgefac=d / 2.0, label=f"{d}-regular")


def popdyn(model, y=0.0, N=131072, relax=400, meas=200, seed=0,
           init=None, damping=0.0, meas_frac=0.5, np_mul=1):
    """种群动力学。y=0 为 RS；y>0 为能量型 SP(y)（重加权 e^{yγ'}）。

    SP(y) 按论文附录实现：每次迭代生成 N*np_mul 个独立候选输出，
    以 e^{yγ} 重要抽样回 N 个 —— np_mul 即论文的 N_p，必须随 y 增大
    （N_p=1 时重加权方差坍缩，种群会跑到伪不动点 (γ,ρ)=(1,0)）。

    返回 dict: g, f, sigma, e(=f), 末态种群 (gam, rho), 诊断量。
    """
    rng = np.random.default_rng(seed)
    cfg = _model_cfg(model)
    if init is None:
        gam = rng.uniform(0.05, 0.95, N)
        rho = rng.uniform(0.0, 2.0, N)
    else:
        gam, rho = init[0].copy(), init[1].copy()

    def sweep(reweight):
        nonlocal gam, rho
        n_out = N * (np_mul if reweight else 1)
        k = cfg["kfun"](n_out, rng).astype(np.int64)
        flat, starts = _draw_inputs(rng, N, k)
        g2, r2, _ = ms_update(flat, k, starts, gam, rho, n_out)
        if damping > 0 and not reweight:
            g2 = (1 - damping) * g2 + damping * gam
            r2 = (1 - damping) * r2 + damping * rho
        if reweight:
            w = np.exp(y * (g2 - g2.max()))
            np.cumsum(w, out=w)
            total = w[-1]
            if not np.isfinite(total) or total <= 0:
                idx = rng.integers(0, n_out, N)          # 退化保护
            else:
                w /= total
                idx = np.searchsorted(w, rng.random(N),
                                      side="right").astype(np.int64)
                np.clip(idx, 0, n_out - 1, out=idx)
            gam, rho = g2[idx], r2[idx]
        else:
            gam, rho = g2, r2

    for _ in range(relax):
        sweep(y > 0)

    M = max(1000, int(N * meas_frac))
    ef = cfg["edgefac"]
    sv = svf = se = sef = 0.0
    gm = 0.0
    for _ in range(meas):
        sweep(y > 0)
        dv = cfg["dfun"](M, rng).astype(np.int64)
        flat, starts = _draw_inputs(rng, N, dv)
        fv = fhat_vertex(flat, dv, starts, gam, rho, M)
        wv = np.exp(-y * fv)
        sv += float(wv.mean())
        svf += float((fv * wv).mean())
        i1 = rng.integers(0, N, M)
        i2 = rng.integers(0, N, M)
        fe = fhat_edge(gam[i1], rho[i1], gam[i2], rho[i2])
        we = np.exp(-y * fe)
        se += float(we.mean())
        sef += float((fe * we).mean())
        gm += float(gam.mean())

    sv /= meas; svf /= meas; se /= meas; sef /= meas
    if y > 0:
        g = -(np.log(sv) - ef * np.log(se)) / y
        f = svf / sv - ef * sef / se
        sigma = y * (f - g)
    else:
        f = svf - ef * sef
        g, sigma = f, 0.0
    return dict(g=g, f=f, e=f, sigma=sigma, gam=gam, rho=rho,
                mean_gamma=gm / meas, N=N, relax=relax, meas=meas,
                y=y, label=cfg["label"], edgefac=ef)


def scan_model(model, ys=(0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0),
               N=131072, relax=400, meas=200, seed=0, bisect=3, **kw):
    """对单模型：RS 基线 + y 扫描 + 定位 y*（Σ^e=0）。

    返回 dict：rs, scan(列表), y_star, theta（RS 稳定时 theta = e_RS, y_star = 0）。
    """
    rs = popdyn(model, y=0.0, N=N, relax=relax, meas=meas, seed=seed, **kw)
    scan = []
    gam, rho = rs["gam"], rs["rho"]
    for y in ys:
        r = popdyn(model, y=y, N=N, relax=relax, meas=meas, seed=seed + 1,
                   init=(gam, rho), **kw)
        scan.append(dict(y=y, g=r["g"], f=r["f"], sigma=r["sigma"],
                         mean_gamma=r["mean_gamma"]))
        gam, rho = r["gam"], r["rho"]
    y_star, theta = 0.0, rs["e"]
    hist = [(d["y"], d["sigma"]) for d in scan]
    for (ya, sa), (yb, sb) in zip(hist, hist[1:]):
        if sa > 0 >= sb:
            lo, hi = ya, yb
            for _ in range(bisect):
                ym = 0.5 * (lo + hi)
                r = popdyn(model, y=ym, N=N, relax=relax, meas=meas,
                           seed=seed + 2, init=(gam, rho), **kw)
                if r["sigma"] > 0:
                    lo = ym
                else:
                    hi = ym
            y_star = 0.5 * (lo + hi)
            r = popdyn(model, y=y_star, N=N, relax=relax, meas=meas,
                       seed=seed + 3, init=(gam, rho), **kw)
            y_star, theta = y_star, r["f"]
            break
    return dict(rs=rs["e"], scan=scan, y_star=y_star, theta=theta)
