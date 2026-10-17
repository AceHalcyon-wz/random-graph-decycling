# -*- coding: utf-8 -*-
"""
核心库的不变量与已知值检查 (pytest 或 python -m tests.test_decycling).

三类检查:
  A. 结构性不变量 —— 不依赖任何调参, 违反即实现有误:
     2-核剥叶幂等 / 次临界判据 / 恒等式 r(c) = (c-2)/2 + q(c) /
     one_shot 的 bang-bang 最优性 / 森林 EGF 递推对暴力枚举
  B. 已知解析值 —— d=3 正则图去环数 = ceil((n+2)/4) (外部已知定理,
     只作校准基准, 不进入任何证明链)
  C. 常数回归 —— 钉住手稿常数表的取值, 防止重构静默改变数值
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from decycling import egf, graphs, mathcore as mc, sa as sa_mod

#: 伪森林总数 (每分量树或单环), k = 1..5; 由 EGF 独立复核, 非外部数据
PSEUDO_TOTALS = {1: 1, 2: 2, 3: 8, 4: 57, 5: 608}


def _check(cond, msg):
    if not cond:
        raise AssertionError(msg)


# ----------------------------------------------------------------------------
# A. 结构性不变量
# ----------------------------------------------------------------------------

def test_peel_idempotent():
    """核的核 = 核."""
    for c in (1.05, 1.5, 3.0, 8.0):
        ac = mc.analytic_core(c)
        pi = mc.pois(ac["lam"])
        pi[0] = pi[1] = 0.0
        mu, mass, _ = mc.peel(pi)
        mu2, mass2, _ = mc.peel(mu)
        _check(abs(mass - mass2) <= 1e-14 * max(1.0, mass),
               f"peel 非幂等 c={c}: {mass} vs {mass2}")
        _check(np.max(np.abs(mu - mu2)) <= 1e-14,
               f"peel 非幂等 (分布) c={c}")


def test_peel_subcritical_is_empty():
    """次临界 (nu <= 1) 时 2-核为空, 且 zeta 恰为 0."""
    for lam in (0.3, 0.6, 0.9):
        rho = mc.pois(lam)
        mu, mass, z = mc.peel(rho)
        dbar = float(np.dot(np.arange(len(rho), dtype=float), rho))
        nu = float(np.dot(np.arange(len(rho), dtype=float) ** 2, rho)) / dbar - 1
        _check(mass == 0.0 and z == 0.0,
               f"lam={lam}: 次临界却报出正核 mass={mass} zeta={z}")


def test_peel_supercritical_positive():
    """超临界时 2-核非空, 且残余超额度 >= 1."""
    for c in (2.0, 3.0, 8.0):
        ac = mc.analytic_core(c)
        pi = mc.pois(ac["lam"])
        pi[0] = pi[1] = 0.0
        mu, mass, z = mc.peel(pi)
        _check(mass > 0 and z > 0, f"c={c}: 核却为空")
        j = np.arange(len(mu), dtype=float)
        nu = float(np.dot(j * (j - 1), mu)) / float(np.dot(j, mu))
        _check(nu >= 1.0 - 1e-12, f"c={c}: 核超额度 {nu} < 1")


def test_core_zeta_residual():
    """zeta 是 h(z)=0 的根 (残差为机器精度)."""
    j = np.arange(mc.KMAX + 1, dtype=float)
    for c in (1.05, 1.5, 3.0, 8.0):
        ac = mc.analytic_core(c)
        pi = mc.pois(ac["lam"])
        pi[0] = pi[1] = 0.0
        _, _, z = mc.peel(pi)
        dbar = float(np.dot(j, pi))
        w = j * pi / dbar
        idx = np.arange(1, mc.KMAX + 1, dtype=float)
        resid = abs(mc._h_and_dh(w[1:], idx, z)[0])
        _check(resid <= 1e-13, f"c={c}: |h(zeta)| = {resid}")


def test_r_identity():
    """恒等式 r(c) = m2 - n2 = (c-2)/2 + q(c) (分量-超额会计)."""
    for c in (1.5, 2.0, 3.0, 4.0, 6.0, 8.0):
        lhs = mc.r_const(c)
        rhs = (c - 2) / 2 + mc.q_comp(c)
        _check(abs(lhs - rhs) <= 1e-12 * max(1.0, abs(lhs)),
               f"c={c}: r={lhs} != (c-2)/2+q={rhs}")


def test_one_shot_bang_bang():
    """one_shot 的最优解满足: 阈值类之上的全部删除, 阈值类取分数."""
    for c in (1.5, 3.0, 8.0):
        p = mc.pois(c)
        cost, J, th = mc.u_oneshot_G(c)
        _check(J is not None and 0.0 <= th <= 1.0, f"c={c}: (J,theta)=({J},{th})")
        j = np.arange(mc.KMAX + 1, dtype=float)
        keep = np.where(np.arange(mc.KMAX + 1) >= J, 0.0, 1.0)
        keep[J] = 1.0 - th
        nu = float(np.dot(p * keep, j * (j - 1))) / c
        _check(abs(nu - 1.0) <= 1e-9, f"c={c}: 约束未饱和 nu={nu}")


def test_egf_against_brute_force():
    """森林计数 EGF 递推 vs 暴力枚举 (k <= 5), 总数对 OEIS A001858."""
    known = {1: 1, 2: 2, 3: 7, 4: 38, 5: 291}
    for k in range(1, 6):
        cnt = egf.brute_force_forest_counts(k)
        _check(sum(cnt) == known[k],
               f"k={k}: 森林总数 {sum(cnt)} != {known[k]}")
        for x in (0.1, 1.0, 3.7):
            lhs = sum(cnt[e] * x ** e for e in range(k + 1))
            rhs = np.exp(k * np.log(x) + math.lgamma(k + 1)
                         + egf.logA_table(k, x)[k])
            _check(abs(lhs - rhs) / max(1e-300, abs(lhs)) < 1e-9,
                   f"k={k} x={x}: brute={lhs} EGF={rhs}")


def test_csr_roundtrip():
    """CSR 构造的自检: 端点全在范围内且 start 闭合."""
    rng = np.random.default_rng(0)
    u, v = graphs.gen_er(5000, 3.0, rng)
    start, nbr = graphs.build_csr(5000, u, v)
    _check(int(start[-1]) == len(nbr), "CSR 不闭合")
    _check(len(nbr) == 2 * len(u), "CSR 边数不符")


def test_peel_core_matches_round_peeling():
    """分轮向量剥叶与两轮纯 numpy 剥叶给出同一个 2-核."""
    rng = np.random.default_rng(1)
    n = 20000
    u, v = graphs.gen_er(n, 3.0, rng)
    start, nbr = graphs.build_csr(n, u, v)
    a = np.ones(n, dtype=bool)
    m1, _ = graphs.peel_core(start, nbr, a)
    _, _, n_core, _, _ = graphs.two_core_np(n, u.astype(np.int64),
                                            v.astype(np.int64))
    _check(int(m1.sum()) == n_core,
           f"2-核顶点数不符: {int(m1.sum())} vs {n_core}")


# ----------------------------------------------------------------------------
# B. 已知解析值 (外部校准基准)
# ----------------------------------------------------------------------------

def test_cubic_calibration():
    """d=3: 确定性下界 = ceil((n+2)/4) (与 a.a.s. 精确值一致)."""
    n = 8000
    rng = np.random.default_rng(4242)
    u, v = graphs.sample_regular_edges(n, 3, rng)
    _, ae, n_core, m_core, deg_core = graphs.two_core_np(
        n, u.astype(np.int64), v.astype(np.int64))
    _check(n_core == n, "三正则图应全为 2-核")
    lo = graphs.sorted_excess_bound(deg_core, n_core, m_core, n) * n
    _check(abs(lo - (n + 2) / 4) <= 1.0,
           f"d=3 下界 {lo} != (n+2)/4 = {(n + 2) / 4}")


def test_greedy_certificate_valid():
    """贪心 FVS 输出经独立并查集验证为有效去环集."""
    rng = np.random.default_rng(7)
    n = 4000
    u, v = graphs.gen_er(n, 3.0, rng)
    alive, ae, n_core, _, _ = graphs.two_core_np(n, u.astype(np.int64),
                                                 v.astype(np.int64))
    pos = np.full(n, -1, dtype=np.int32)
    pos[np.where(alive)[0]] = np.arange(n_core, dtype=np.int32)
    adj = graphs.build_adj(n_core, pos[u[ae]], pos[v[ae]])
    S = sa_mod.greedy_fvs(adj, n_core)
    _check(sa_mod.verify_fvs(adj, n_core, S), "贪心输出不是有效 FVS")


# ----------------------------------------------------------------------------
# C. 常数回归 (钉住手稿常数表; 2026-08 第三轮会话修正 u* 后的取值)
# ----------------------------------------------------------------------------

#: (c, Psi, 1-alpha*, r, u_1, u*)
REGRESSION = [
    (1.5, 0.0114, 0.0015, 0.0367, 0.0452, 0.0183),
    (2.0, 0.0437, 0.0096, 0.1619, 0.1115, 0.0613),
    (3.0, 0.1125, 0.0483, 0.5542, 0.2521, 0.1585),
    (4.0, 0.1680, 0.1049, 1.0190, 0.3616, 0.2431),
    (6.0, 0.2418, 0.2233, 2.0025, 0.5358, 0.3695),
    (8.0, 0.2865, 0.3224, 3.0003, 0.6480, 0.4575),
]


def test_constant_regression():
    """手稿 2.6 节常数表的取值 (4 位小数)."""
    for c, psi, oma, r, u1, us in REGRESSION:
        got = (mc.psi_const(c), 1 - mc.alpha_star(c), mc.r_const(c),
               mc.u_oneshot_G(c)[0], mc.multi_round(c)[0])
        want = (psi, oma, r, u1, us)
        for name, g, w in zip(("Psi", "1-a*", "r", "u_1", "u*"), got, want):
            _check(abs(g - w) <= 5e-5 + 1e-4 * abs(w),
                   f"c={c} {name}: {g:.6f} != {w:.4f}")


def test_bounds_ordering():
    """上界恒不小于下界, 且上界 < 1 (对 c <= 8 非退化)."""
    for c in (1.25, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0):
        b = mc.bounds(c)
        _check(b["upper"] >= b["lower"] - 1e-12,
               f"c={c}: 上界 {b['upper']} < 下界 {b['lower']}")
        _check(b["upper"] < 1.0, f"c={c}: 上界退化为 {b['upper']}")


def test_edge_cases():
    """c <= 1 的边界行为: 各常数退化为 0, 且 alpha* 明确报错."""
    for c in (0.5, 1.0):
        _check(mc.rho_of_c(c) == 0.0, f"c={c}: rho 应为 0")
        _check(mc.psi_const(c) == 0.0, f"c={c}: Psi 应为 0")
        _check(mc.r_const(c) == 0.0, f"c={c}: r 应为 0")
    try:
        mc.alpha_star(1.0)
    except ValueError:
        pass
    else:
        raise AssertionError("alpha_star(1.0) 应抛 ValueError (区间 (1/c,1) 为空)")


# ----------------------------------------------------------------------------
# 定理 D** (连续流体删除)
# ----------------------------------------------------------------------------
#
# 自检用较粗的相对步长 (1e-3, 5e-4) 以控制耗时; 精度的独立确认见
# test_u_fluid_convergence (在 c=3 上与精细步长对照) 与 logs/runs/upper_fluid_ode.txt.

FLUID_RELS = (1e-3, 5e-4)

FLUID_REGRESSION = [
    # c,    u_inf (定理 D**),   u* (定理 D*, bang-bang 整类扫描)
    (1.5, 0.013504, 0.018255),
    (2.0, 0.050792, 0.061333),
    (3.0, 0.140724, 0.158545),
    (4.0, 0.222195, 0.243117),
    (6.0, 0.347305, 0.369545),
    (8.0, 0.435973, 0.457457),
]


def test_core_profile_matches_n2():
    """core_profile 的总质量 = 2-核顶点密度 n2(c), 且剥叶幂等."""
    for c in (1.25, 1.5, 3.0, 8.0, 12.0):
        mu = mc.core_profile(c)
        ac = mc.analytic_core(c)
        _check(abs(mu.sum() - ac["n2"]) <= 1e-12 * max(1.0, ac["n2"]),
               f"c={c}: sum(mu)={mu.sum():.12f} != n2={ac['n2']:.12f}")
        mu2, _, _ = mc.peel(mu)
        _check(np.max(np.abs(mu - mu2)) <= 1e-14, f"c={c}: 初始核度分布非幂等")


def test_core_excess_identity():
    """2-核的平均超额度恒等于 c:  nu = sum k(k-1)mu_k / sum k mu_k = c.

    由 mu_k = e^{-lam} lam^k / k! (k>=2) 得 sum k(k-1)mu_k = lam^2,
    sum k mu_k = lam(1 - e^{-lam}) = lam*rho, 故 nu = lam/rho = c*rho/rho = c.
    """
    idx = np.arange(mc.KMAX + 1, dtype=float)
    for c in (1.25, 1.5, 3.0, 8.0, 12.0, 20.0):
        mu = mc.core_profile(c)
        S = float(np.dot(idx, mu))
        nu = float(np.dot(idx * (idx - 1), mu)) / S
        _check(abs(nu - c) <= 1e-9 * max(1.0, c),
               f"c={c}: 核平均超额度 nu={nu:.10f} != c")


def test_u_fluid_convergence():
    """ODE 的 rel 外推与更精细的步长一致 (相对 1e-4 以内)."""
    fine = mc.u_fluid_extrap(3.0, rels=(1e-4, 5e-5))
    coarse = mc.u_fluid_extrap(3.0, rels=FLUID_RELS)
    _check(abs(fine - coarse) <= 1e-4 * fine,
           f"外推不一致: 粗={coarse:.8f} 细={fine:.8f}")


def test_u_fluid_beats_multi_round():
    """定理 D** 严格优于定理 D*, 且仍不小于下界.

    连续策略的删除集是自适应定义的, 而 D* 一次性删掉整类, 故 u_inf <= u*.
    """
    for c in (1.5, 2.0, 3.0, 4.0, 6.0, 8.0):
        b = mc.bounds(c)
        ui = mc.u_fluid_extrap(c, rels=FLUID_RELS)
        _check(ui <= b["u_star"] + 1e-12,
               f"c={c}: u_inf={ui:.6f} 未优于 u*={b['u_star']:.6f}")
        _check(ui >= b["lower"] - 1e-12,
               f"c={c}: u_inf={ui:.6f} 低于下界 {b['lower']:.6f}")


def test_u_fluid_regression():
    """u_inf(c) 与 u*(c) 的回归值 (6 位)."""
    for c, ui_want, us_want in FLUID_REGRESSION:
        ui = mc.u_fluid_extrap(c, rels=FLUID_RELS)
        _check(abs(ui - ui_want) <= 2e-4,
               f"c={c} u_inf: {ui:.6f} != {ui_want:.6f}")
        us = mc.multi_round(c)[0]
        _check(abs(us - us_want) <= 5e-5 + 1e-4 * abs(us_want),
               f"c={c} u*: {us:.6f} != {us_want:.6f}")


def test_pseudoforest_egf_vs_bruteforce():
    """定理 E 的计数恒等式: 伪森林 EGF 递推对 k<=5 的全体边子集暴力枚举.

    指数上多出的 U(u) (连通单环图 EGF) 只把森林计数抬高一个多项式因子, 这是
    定理 E 的全部机制. 这里钉住: (i) 伪森林总数 1,2,8,57,608; (ii) 连通单环
    图计数 1,15,222 (m=5 一项已独立手算核对); (iii) 带权计数 Σ_F x^{|E(F)|}
    与 k! x^k [u^k]exp(T/x + U) 一致到机器精度.
    """
    kmax = 5
    lc = egf.unicyclic_ln_coeffs(kmax + 1)
    unicyclic = [round(math.exp(lc[m] + math.lgamma(m + 1))) for m in (3, 4, 5)]
    _check(unicyclic == [1, 15, 222],
           f"连通单环图计数 {unicyclic} != [1, 15, 222]")
    for k in range(1, kmax + 1):
        cnt = egf.brute_force_pseudoforest_counts(k)
        tot = sum(cnt)
        _check(tot == PSEUDO_TOTALS[k],
               f"k={k}: 伪森林总数 {tot} != {PSEUDO_TOTALS[k]}")
        for x in (0.1, 1.0, 3.7):
            lhs = sum(cnt[e] * x ** e for e in range(k + 1))
            rhs = math.exp(k * math.log(x) + math.lgamma(k + 1)
                           + egf.logA_table_pseudo(k, x, lc)[k])
            _check(abs(lhs - rhs) <= 1e-9 * abs(lhs),
                   f"k={k} x={x}: brute={lhs} EGF={rhs}")


def test_pseudoforest_same_exponent_rate():
    """定理 E 的关键数值不变量: 伪森林与森林的一阶矩指数同率.

    三条同时钉住 (c=8, α=α*):(i) 伪森林指数处处不低于森林指数 (森林是特例,
    违反即实现有误); (ii) 差值随 n 下降且为 O(ln k / n) 量级 —— 若单环分量
    有 Θ(n) 的指数贡献, 差值会收敛到一个正的常数; (iii) 两者都从下方趋于
    g(α). 注意: 这三条一起否证了 "E_0 与 φ/n 相差 Θ(n)" 的可能.
    """
    c = 8.0
    a = mc.alpha_star(c)
    lc_cache = {}
    vals = []
    for n in (500, 1000, 2000):
        k = int(round(a * n))
        kmax = min(int(0.995 * n), n - 2)
        if kmax not in lc_cache:
            lc_cache[kmax] = egf.unicyclic_ln_coeffs(kmax)
        x = c / (n - c)
        sf = egf.lnE_forests(n, k, c, egf.logA_table(kmax, x)) / n
        sp = egf.lnE_pseudoforests(
            n, k, c, egf.logA_table_pseudo(kmax, x, lc_cache[kmax])) / n
        vals.append((n, k, sf, sp))
    for n, k, sf, sp in vals:
        _check(sp >= sf - 1e-12,
               f"n={n}: 伪森林指数 {sp:.8f} < 森林指数 {sf:.8f}")
        _check(sp <= egf.s_user(a, c) + 1e-12,
               f"n={n}: 伪森林指数 {sp:.8f} 超过 Cauchy 界 {egf.s_user(a, c):.8f}")
    diffs = [sp - sf for _, _, sf, sp in vals]
    _check(diffs[-1] < diffs[0],
           f"差值未随 n 下降: {diffs}")
    _check(diffs[-1] < 0.25 * math.log(vals[-1][1]) / vals[-1][0] * 5,
           f"差值 {diffs[-1]:.3e} 不在 O(ln k / n) 量级 "
           f"(上界 {0.25 * math.log(vals[-1][1]) / vals[-1][0] * 5:.3e})")


def test_u_fluid_policy_top_is_best():
    """调度参数下沉后的不变量: top 调度在全部被测 c 上最便宜.

    2026-08-31 第六轮: research/bounds/upper_fluid_ode.py 的 ode / ode_policy 积分器本体下沉到
    mathcore.u_fluid(policy=...), 两处实现合并为一 (合并前后 18 个基线数值逐位
    一致, 见 logs/merge_verify_20260831.json)。本自检钉住 (i) 合并后的调度比较
    仍复现第 3 轮记录的结论 (c=3: top 0.140774 < second 0.140847 < mid 0.142149
    << bottom 0.554206), 以及 (ii) 四个 policy 都是可行删除规则, 故其代价全部
    不低于下界 —— 调度比较只是"哪个上界更好", 不影响任何上界的有效性。
    """
    for c in (1.5, 3.0, 8.0):
        costs = {p: mc.u_fluid(c, rel=0.01, dt0=1e-4, policy=p)[0]
                 for p in ("top", "second", "mid", "bottom")}
        _check(costs["top"] <= min(costs.values()) + 1e-12,
               f"c={c}: top 不是最便宜的调度: {costs}")
        lo = mc.bounds(c)["lower"]
        for p, v in costs.items():
            _check(v >= lo - 1e-12,
                   f"c={c} policy={p}: 代价 {v:.6f} 低于下界 {lo:.6f}")


def test_cavity_energy_estimator_exact_on_trees():
    """第 7 轮的关键修正: e(β) = ⟨q0_i⟩ 必须等于**精确**热力学能量密度.

    第 4/6 轮用 `np.gradient` 对 Φ 做有限差分求 e = −dΦ/dβ, β 网格
    (0.5,1,2,4,8,12,16) 在 Φ 陡降区间的间距为 3, 离散误差 ~1e-1, 足以把 e
    压到已证下界 ℓ(c) 之下, 从而制造 "RS 支被证伪" 的假象 (第 6 轮记录 B 节).
    现改为精确估计器: 能量算符 E = Σ_i 1[A_i=空], 故 e = ⟨q0_i⟩; 等价地由
    Bethe 自由能对消息驻定, −∂Φ/∂β 只作用在 z_i 的 w(0)=e^{−β} 项上.

    本自检在**树**上钉住该口径 (树上 Bethe 边际精确), 与全体合法组态的暴力
    枚举逐位吻合, 容差 1e-9. 这是空腔管线唯一的绝对校准点.
    """
    from decycling import cavity as cv

    trees = {
        "path4": [[1], [0, 2], [1, 3], [2]],
        "star5": [[1, 2, 3, 4, 5], [0], [0], [0], [0], [0]],
        "tree9": [[1, 2], [0, 3, 4], [0, 5, 6], [1, 7], [1, 8], [2], [2],
                  [3], [4]],
    }
    for name, adj in trees.items():
        for beta in (0.3, 0.7, 1.5, 3.0, 8.0):
            exact = cv.brute_force_mean_energy(adj, beta)
            bethe = cv.bethe_vertex_empty(adj, beta, seed=0)
            _check(abs(exact - bethe) < 1e-9,
                   f"{name} β={beta}: 精确 ⟨E⟩/n={exact:.12f} 与 "
                   f"Bethe ⟨q0_i⟩={bethe:.12f} 不符")


def test_cavity_bp_popdyn_reports_consistent_e():
    """种群动力学的 Φ 与 e 必须满足驻定恒等式 −∂Φ/∂β|_{msgs frozen} = e.

    该恒等式与"种群是否收敛"无关: 冻结消息后 z_ij 不依赖 β, 只有 z_i 的
    w(0)=e^{−β} 项依赖. 它是 s = Φ+βe 可信的**必要**条件 —— 第 6 轮报的
    s 随 β 上升正是违反了它 (经查为未收敛 + 有限差分双重假象).

    实现要点 (第 7 轮踩过的坑): 三个 β 必须共用**同一组随机数**, 否则 MC
    噪声被 1/(2h) 放大成 O(1). 误差应随 h² 收敛到 0 (中心差分的离散误差).
    """
    from decycling import cavity as cv

    cfg = cv._model_cfg(("er", 3.0))
    rng = np.random.default_rng(0)
    N, beta = 8192, 2.0
    q0 = rng.uniform(0.2, 0.8, N)
    qR = rng.uniform(0.0, 0.5, N) * (1.0 - q0)
    for _ in range(300):
        k = cfg["kfun"](N, rng).astype(np.int64)
        flat, starts = cv._draw_inputs(rng, N, k)
        q0, qR = cv.bp_update(flat, k, starts, q0, qR, N, beta)

    M = 200000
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

    _, e0 = phi_e(beta)
    errs = []
    for h in (0.5, 0.2, 0.05):
        pp, _ = phi_e(beta + h)
        pm, _ = phi_e(beta - h)
        errs.append(abs(-(pp - pm) / (2 * h) - e0))
    # 中心差分的离散误差为 O(h²): h 缩小 2.5 倍, 误差应缩小 ~6.25 倍
    _check(errs[-1] < errs[0] / 6.0,
           f"−∂Φ/∂β 的误差未随 h² 收敛到 0 (h=0.5/0.2/0.05 的误差 {errs})")
    _check(errs[-1] < 1e-4,
           f"驻定恒等式在 h=0.05 处仍有 {errs[-1]:.2e} 的残差")


def test_regular_swap_valid_and_uniform():
    """双边交换采样器 (R9-C): 度序列保持、简单性、均匀性三类验证.

    均匀性用两个独立统计量:
      (i) 边边缘频率 P((0,1)∈E) ≈ d/(n−1)（均匀简单 d-正则图的精确值）;
      (ii) 三角计数均值与**精确**拒绝采样器 (d=3) 的统计一致（3σ 内）。
    d=16 一档是纯拒绝采样不可达的区间（接受率 ~1e-11），只查结构。
    """
    rng = np.random.default_rng(7)

    def tri_count(n, lo, hi):
        adj = [set() for _ in range(n)]
        for a, b in zip(lo, hi):
            adj[int(a)].add(int(b))
            adj[int(b)].add(int(a))
        t = 0
        for a, b in zip(lo, hi):
            t += len(adj[int(a)] & adj[int(b)])
        return t // 3

    def check_simple_regular(n, d, lo, hi):
        _check(len(lo) == n * d // 2, f"边数错: {len(lo)} != {n*d//2}")
        _check(not (lo == hi).any(), "存在自环")
        key = lo.astype(np.int64) * n + hi.astype(np.int64)
        _check(len(np.unique(key)) == len(key), "存在重边")
        deg = np.bincount(np.concatenate([lo, hi]), minlength=n)
        _check((deg == d).all(), f"度序列破坏: {deg.min()}..{deg.max()}")

    # (i) 边边缘频率: n=120, d=3, 理论值 3/119
    n, d, nsamp = 120, 3, 500
    hit = 0
    tris_swap = []
    for s in range(nsamp):
        lo, hi = graphs.sample_regular_edges_swap(n, d, rng)
        check_simple_regular(n, d, lo, hi)
        tris_swap.append(tri_count(n, lo, hi))
        key = lo.astype(np.int64) * n + hi.astype(np.int64)
        hit += int((key == 1).any())
    p_edge = hit / nsamp
    theo = d / (n - 1)
    se = math.sqrt(theo * (1 - theo) / nsamp)
    _check(abs(p_edge - theo) < 3.5 * se + 0.01,
           f"边边缘频率 {p_edge:.4f} 偏离理论值 {theo:.4f} (se={se:.4f})")

    # (ii) 三角计数均值 vs 拒绝采样（d=3, 精确均匀）
    tris_rej = []
    for s in range(nsamp):
        lo, hi = graphs.sample_regular_edges(n, d, rng)
        tris_rej.append(tri_count(n, lo, hi))
    m1, m2 = np.mean(tris_swap), np.mean(tris_rej)
    se_diff = math.sqrt(np.var(tris_swap) / nsamp + np.var(tris_rej) / nsamp)
    _check(abs(m1 - m2) < 3.5 * se_diff,
           f"三角计数均值不一致: swap={m1:.3f} vs reject={m2:.3f} "
           f"(se={se_diff:.3f})")

    # (iii) d=16 结构检查（纯拒绝采样不可达的区间）
    lo, hi = graphs.sample_regular_edges_swap(2000, 16, rng)
    check_simple_regular(2000, 16, lo, hi)


def test_sample_er_edges_block_uniform():
    """sample_er_edges 的分块均匀性（2026-09-02 slot 截断 bug 回归钉）.

    旧版对 unique 候选池排序后取前 m 个, 等价于系统性排除尾部 ~6% 的
    slot 空间: 前 70% 顶点平均度偏高 ~6%、尾部顶点偏低最多 ~20%
    (n=2e5, c=3 时分块度 3.17~3.22 / 2.42~2.88). 修复后应全块 ~c.
    校验: 10 个编号分块的平均度全部落在 c ± 5·sqrt(c/(n/10)) 内,
    外加边数 ~ Poisson(cn/2) (5σ) 与简单性.
    """
    rng = np.random.default_rng(11)
    n, c = 60000, 3.0
    src, dst = graphs.sample_er_edges(n, c, rng)
    _check(len(src) == len(dst), "src/dst 长度不一致")
    _check(not (src == dst).any(), "存在自环")
    key = np.minimum(src, dst).astype(np.int64) * n + np.maximum(src, dst)
    _check(len(np.unique(key)) == len(key), "存在重边")
    m_exp = c * n / 2
    se_m = math.sqrt(m_exp)
    _check(abs(len(src) - m_exp) < 5 * se_m,
           f"边数 {len(src)} 偏离 Poisson 均值 {m_exp:.0f} 超过 5σ")
    deg = np.bincount(np.concatenate([src, dst]), minlength=n)
    nb = 10
    tol = 5 * math.sqrt(c / (n / nb))
    worst = 0.0
    for b in range(nb):
        mu = deg[b * n // nb:(b + 1) * n // nb].mean()
        worst = max(worst, abs(mu - c))
    _check(worst < tol,
           f"分块平均度最大偏差 {worst:.4f} 超过 5σ={tol:.4f} "
           f"(slot 截断 bug 回归)")


def test_cavity_instance_bp_on_trees():
    """核心库实例 BP 在树上必须与精确树 BP 逐消息一致（<1e-10）.

    回归钉（第 9 轮发现的槽位定向 bug）：消息 (i→j) 的输入是"进入 i 的
    消息"，聚合必须按 dst 分组。第 4–8 轮 research/ 脚本按 src 分组，
    在本测试的树上给出 ~16% 的顶点空概率误差（精确值 0.092709 对
    错误值 0.107339），且在 |λ_相干|>1 时伪造"周期-2 失稳"。
    """
    from decycling import cavity as cv

    adj = [[1, 4], [0, 2], [1, 3], [2], [0, 5], [4]]
    n = len(adj)
    u, v = [], []
    for i, nb in enumerate(adj):
        for j in nb:
            if i < j:
                u.append(i)
                v.append(j)
    g = cv.instance_bp_build(n, u, v)
    for beta in (0.7, 2.0, 4.0):
        q0, qR, it, diff, conv = cv.instance_bp_run(g, beta, damp=0.5,
                                                    tol=1e-13, seed=0)
        _check(conv, f"树上实例 BP 未收敛 beta={beta}")
        msg_ref = cv._tree_msgs(adj, beta, seed=0)
        src, dst = g["src"], g["dst"]
        worst = 0.0
        for p in range(len(src)):
            ref = msg_ref[(int(src[p]), int(dst[p]))]
            worst = max(worst, abs(q0[p] - ref[0]), abs(qR[p] - ref[1]))
        _check(worst < 1e-10,
               f"实例 BP 与树精确解偏差 {worst:.2e} (beta={beta})")
        m = cv.instance_bp_measure(g, q0, qR, beta, edgefac=1.0)
        exact = cv.bethe_vertex_empty(adj, beta, seed=0)
        _check(abs(m["e"] - exact) < 1e-12,
               f"顶点空概率 {m['e']:.8f} != 精确 {exact:.8f}")


def test_secondmoment_W_vs_brute():
    """加权森林求值器 W（多变量 EGF，禁核-核边）对暴力枚举，< 1e-9。"""
    from decycling import secondmoment as sm
    for sizes, u in [([2], 2), ([3, 2], 2), ([2, 2, 2], 1), ([4], 3)]:
        for lam in (0.13, 0.41):
            f1 = sm.weighted_forest_count(sizes, u, lam)
            f2 = sm.brute_weighted_forest(list(sizes) + [1.0] * u, lam,
                                          forbid_first=len(sizes))
            _check(abs(f1 / f2 - 1) < 1e-9,
                   f"W sizes={sizes} u={u} lam={lam}: 比值 {f1 / f2:.12f}")


def test_secondmoment_Bjk_reduction_vs_brute():
    """缩减恒等式 B_j,k = sum lam^|gJ| W^2 对暴力森林对枚举，< 1e-9。"""
    from decycling import secondmoment as sm
    for (j, k) in ((1, 4), (2, 4), (3, 5)):
        for lam in (0.21, 0.5):
            b1 = sm.B_jk_exact(j, k, lam)
            b2 = sm.brute_pair_count(j, k, lam)
            _check(abs(b1 / b2 - 1) < 1e-9,
                   f"B j={j} k={k} lam={lam}: 比值 {b1 / b2:.12f}")


def test_secondmoment_R0_endpoint_and_assembly():
    """R0 的端点恒等式 R0(a) = -g(a)，及有限 n 退火求和项与 R0 的装配一致。"""
    from decycling import secondmoment as sm
    for (a, c) in ((0.8, 3.0), (0.9, 2.0)):
        r0_end = sm.R0_rate(a - 1e-12, a, c)
        _check(abs(r0_end + mc.g_theoremB(a, c)) < 1e-6,
               f"端点恒等式失效 a={a} c={c}: R0={r0_end}, -g={-mc.g_theoremB(a, c)}")
    # 装配：n=200 与 n=400 的 (1/n) ln 精确退火求和项应收敛到 R0（偏差减半量级）
    devs = []
    for n in (200, 400):
        c, a = 3.0, 0.9
        k = int(round(a * n))
        j = int(round(0.8 * n))
        exact = sm.annealed_summand_ln(n, k, j, c) / n
        devs.append(abs(exact - sm.R0_rate(j / n, a, c)))
    _check(devs[1] < devs[0] and devs[0] < 0.05,
           f"装配收敛性异常: dev200={devs[0]:.4f} dev400={devs[1]:.4f}")


# ----------------------------------------------------------------------------
# 定理 F（条件化一阶矩下界）—— 第 13 轮固化
# ----------------------------------------------------------------------------


def test_theoremF_legendre_duality():
    """fk 与 phihat 的 Legendre 互逆性：max_b[phihat(b)+b ln l] == fk(a,l)。"""
    from decycling import condmoment as CM
    worst = 0.0
    for a in (0.3, 0.6, 0.9):
        for l in (0.5, 2.0, 5.0):
            bs = np.linspace(1e-7, a - 1e-9, 20001)
            lhs = max(CM.phihat(b, a) + b * math.log(l) for b in bs)
            worst = max(worst, abs(lhs - CM.fk(a, l)))
    _check(worst < 1e-9, f"Legendre 对偶最大偏差 {worst:.3e} >= 1e-9")


def test_theoremF_reduces_to_theoremB():
    """闭式在 l=c 处必须还原定理 B 的常数：fk = a ln(ca) + 1/(2c)，g_p == g_theoremB。"""
    from decycling import condmoment as CM
    for c in (1.5, 2.0, 3.0, 8.0):
        for a in (0.5, 0.7, 0.9):
            if a * c < 1:
                continue                      # 非凝聚分支，不适用
            ref = a * math.log(c * a) + 1.0 / (2 * c)
            _check(abs(CM.fk(a, c) - ref) < 1e-12,
                   f"fk({a},{c}) = {CM.fk(a,c)} != {ref}")
            _check(abs(CM.g_p(a, c) - mc.g_theoremB(a, c)) < 1e-12,
                   f"g_p({a},{c}) = {CM.g_p(a,c)} != g_theoremB = {mc.g_theoremB(a,c)}")


def test_theoremF_gm_le_gp():
    """结构性：条件化只减不增，g_m(a,c) <= g_p(a,c) + tol（网格容差）。"""
    from decycling import condmoment as CM
    worst = 0.0
    for c in (1.5, 2.0, 3.0, 6.0, 8.0):
        for a in np.linspace(0.05, 0.98, 40):
            worst = max(worst, CM.g_m(a, c) - CM.g_p(a, c))
    _check(worst < 1e-9, f"g_m 超过 g_p 达 {worst:.3e}（条件化不可能增加计数）")


def test_theoremF_forest_totals_dp():
    """精确对数域 DP 的森林总数序列 == A001858 已知值（相对误差 < 1e-6）。"""
    from decycling import forestcount as FC
    seq = FC.forest_totals(8)
    for i, (got, want) in enumerate(zip(seq, FC.FOREST_TOTALS_KNOWN[:8]), 1):
        _check(abs(got / want - 1) < 1e-6,
               f"k={i}: DP 森林总数 {got:.6g} != 已知 {want}")


def test_theoremF_finite_n_monotone():
    """有限 n 精确指数自下方单调趋近闭式，且残差随 n 递减（n=200,400）。"""
    from decycling import condmoment as CM, forestcount as FC
    for (c, a) in ((3.0, 0.85), (8.0, 0.60)):
        prev, resid_prev = None, None
        for n in (200, 400):
            ep = FC.exponent_gp(n, c, a)
            em = FC.exponent_gm(n, c, a)
            rp = CM.g_p(a, c) - ep
            rm = CM.g_m(a, c) - em
            _check(rp > 0 and rm > 0,
                   f"c={c} a={a} n={n}: 有限 n 指数超过闭式 (残差 {rp:+.4f}/{rm:+.4f})")
            if prev is not None:
                _check(ep > prev[0] and em > prev[1],
                       f"c={c} a={a}: n={n} 处未单调上升")
                _check(rp < resid_prev[0] and rm < resid_prev[1],
                       f"c={c} a={a}: n={n} 处残差未递减")
            prev, resid_prev = (ep, em), (rp, rm)


def test_theoremF_lower_bound_regression():
    """常数回归：l_new = max{Psi, 1-alpha_m} 的取值，且必须仍低于 SA 可行证书。"""
    from decycling import condmoment as CM
    # (c, l_old 期望, l_new 期望, SA 证书上界)
    # 参考值于第 13 轮用"粗扫 400 点 + 二分到 1e-11"的求根器重算；旧版 6000 点
    # 等距扫描步长为 1.25e-4，本身即引入 ~1e-4 误差（c=4 处 0.18016 -> 0.18026）。
    ref = [(2.0, 0.04368, 0.04368, 0.0520), (3.0, 0.11249, 0.11249, 0.1408),
           (4.0, 0.16803, 0.18026, 0.2210), (6.0, 0.24176, 0.29280, 0.3429),
           (8.0, 0.32243, 0.37742, 0.4286)]
    for c, lo_ref, ln_ref, sa in ref:
        lb = CM.lower_bound(c)
        _check(abs(lb["l_old"] - lo_ref) < 5e-5,
               f"c={c}: l_old {lb['l_old']:.5f} != {lo_ref}")
        _check(abs(lb["l_new"] - ln_ref) < 5e-5,
               f"c={c}: l_new {lb['l_new']:.5f} != {ln_ref}")
        _check(lb["l_new"] >= lb["l_old"] - 1e-12,
               f"c={c}: 条件化下界反而变小 ({lb['l_new']} < {lb['l_old']})")
        # 物理一致性：下界必须不超过任何可行去环集（SA 证书）的密度
        _check(lb["l_new"] <= sa + 1e-9,
               f"c={c}: 下界 {lb['l_new']:.5f} 超过 SA 证书 {sa}，下界被证伪")


def main():
    fns = [(k, v) for k, v in sorted(globals().items())
           if k.startswith("test_") and callable(v)]
    failed = 0
    for name, fn in fns:
        try:
            fn()
            print(f"  PASS  {name}")
        except Exception as e:
            failed += 1
            print(f"  FAIL  {name}: {e}")
    print(f"\n{len(fns) - failed}/{len(fns)} passed")
    return 1 if failed else 0




# ----------------------------------------------------------------------------
# 定理 G (度条件化一阶矩, 第 14 轮)
# ----------------------------------------------------------------------------

def test_degcond_rr_stirling_vs_exact():
    """r_R 的 Stirling 率 vs 精确 log_R (经 +b*ln(n) 修正)."""
    from decycling import degcond as DG
    from math import lgamma

    def log_binom(nn, kk):
        return lgamma(nn + 1) - lgamma(kk + 1) - lgamma(nn - kk + 1)

    def log_dfact(even_n):
        if even_n == 0:
            return 0.0
        h = even_n // 2
        return lgamma(even_n + 1) - lgamma(h + 1) - h * math.log(2.0)

    def log_R(D, j, two_m):
        r = D - 2 * j
        rest = two_m - 2 * D + 2 * j
        if r < 0 or r > two_m - D or rest < 0:
            return -np.inf
        return (log_binom(two_m - D, r) + lgamma(r + 1) + log_dfact(rest)
                - log_dfact(two_m))

    for (c, delta, b, n) in [(3.0, 1.5, 0.3, 4000), (8.0, 3.0, 0.5, 4000)]:
        D = int(round(delta * n))
        j = int(round(b * n))
        two_m = int(round(c * n))
        two_m += two_m % 2
        exact = log_R(D, j, two_m) / n + b * math.log(n)
        approx = DG.r_R(delta, b, c)
        _check(abs(exact - approx) < 2e-3,
               "r_R 偏差 c=%s: exact=%.5f approx=%.5f" % (c, exact, approx))


def test_degcond_dust_matching_exact():
    """尘埃闭式在 matching 情形与手推精确解逐项一致."""
    from decycling import degcond as DG
    for alpha, b in ((0.9, 0.15), (0.8, 0.25), (0.6, 0.2)):
        s = np.array([0.0, alpha])
        t2, y, ok = DG.dust_T2(s, b)
        manual = (-b * math.log(2 * b)
                  - (alpha - 2 * b) * math.log(alpha - 2 * b)
                  + alpha * math.log(alpha) - b)
        _check(ok and abs(t2 - manual) < 1e-12,
               "matching T2 不一致: %s vs %s" % (t2, manual))


def test_degcond_block_egf_identity():
    """块 EGF 闭式 (不动点) vs 截断级数; 全-2 度闭式 x/(1-2x)."""
    from decycling import degcond as DG
    from math import comb as _comb

    def closed(x):
        qv = np.arange(len(x), dtype=float)

        def A(z):
            return float(np.sum(qv * x * (1.0 + z) ** np.maximum(qv - 1, 0)))

        def Ap(z):
            return float(np.sum(qv * (qv - 1) * x
                                * (1.0 + z) ** np.maximum(qv - 2, 0)))

        if A(0.0) <= 0:
            return 0.0

        def f(z):
            return A(z) - z

        if f(0.0) <= 0 or Ap(0.0) >= 1.0:
            return None
        hi = 1.0
        while Ap(hi) < 1.0 and hi < 1e6:
            hi *= 2.0
        if Ap(hi) >= 1.0:
            lo2 = 0.0
            for _ in range(200):
                m = 0.5 * (lo2 + hi)
                if Ap(m) < 1.0:
                    lo2 = m
                else:
                    hi = m
            if f(0.5 * (lo2 + hi)) >= 0:
                return None
            hi = 0.5 * (lo2 + hi)
        else:
            while f(hi) > 0:
                hi *= 2.0
        lo = 0.0
        for _ in range(200):
            m = 0.5 * (lo + hi)
            if f(m) > 0:
                lo = m
            else:
                hi = m
        z = 0.5 * (lo + hi)
        y = 1.0 + z
        return float(np.sum(x * y ** qv) - z * z / 2.0)

    def series(x, smax=300):
        Acoef = np.zeros(smax)
        for q in range(1, len(x)):
            if x[q] <= 0:
                continue
            for k in range(min(q - 1, smax - 1) + 1):
                Acoef[k] += q * x[q] * _comb(q - 1, k)
        P = Acoef.copy()
        total = float(np.sum(x))
        for s in range(2, smax + 1):
            newP = np.zeros(smax)
            nz = np.nonzero(P)[0]
            for i in nz:
                top = min(smax - 1 - i, len(Acoef) - 1)
                if top >= 0:
                    newP[i:i + top + 1] += P[i] * Acoef[:top + 1]
            P = newP
            total += P[s - 2] / (s * (s - 1.0))
        return total

    for x in (np.array([0.0, 0.0, 0.1]),
              np.array([0.0, 0.05, 0.03, 0.02]),
              np.array([0.0, 0.0, 0.0, 0.08])):
        bc = closed(x)
        bs = series(x)
        _check(bc is not None and abs(bc - bs) / abs(bc) < 1e-6,
               "块 EGF 闭式 vs 级数不一致: %s vs %s" % (bc, bs))
    bc = closed(np.array([0.0, 0.0, 0.1]))
    _check(abs(bc - 0.1 / 0.8) < 1e-12, "全-2 度闭式错: %s" % bc)


def test_degcond_giant_feasibility():
    """巨树率: qbar<2 不可行; qbar>=2 有限."""
    from decycling import degcond as DG
    gam = np.zeros(8)
    gam[1] = 0.5
    _check(DG.giant_rate(gam) == -np.inf, "qbar<2 应不可行")
    gam = np.zeros(8)
    gam[2] = 0.5
    v = DG.giant_rate(gam)
    # 直接计数: 路径巨树 2^{gn}(gn)!/2 -> 率 = g ln2 + g ln g - g
    _check(np.isfinite(v) and abs(v - (0.5 * math.log(2.0)
                                       + 0.5 * math.log(0.5) - 0.5)) < 1e-12,
           "全-2 巨树 (路径) 率错: %s" % v)
    gam = np.zeros(8)
    gam[0] = 0.3
    _check(DG.giant_rate(gam) == -np.inf, "含 0 度的巨树应不可行")


def test_degcond_split_entropy_identity():
    """一项式多项熵 = 两段式分解 (bug #6 的回归检验, 第 14 轮)."""
    from decycling import degcond as DG
    from math import log
    rng = np.random.default_rng(7)
    pi = DG.pois_profile(3.0, 20)
    for _ in range(5):
        gam = rng.random(21) * pi * 0.4
        d = rng.random(21) * np.maximum(pi - gam, 0.0) * 0.5
        s = gam + d
        one = DG.split_entropy(gam, d, pi)
        two = DG.split_entropy(np.zeros(21), s, pi)
        for gq, sq in zip(gam, s):
            if sq > 0 and 0 < gq < sq:
                two -= gq * log(gq / sq) + (sq - gq) * log(1 - gq / sq)
        _check(abs(one - two) < 1e-12,
               "split_entropy 恒等式破坏: %.10f vs %.10f" % (one, two))


def test_quenchmoment_R2_reduces_to_R1():
    """R_2 在 C = ∅ 时逐位还原第 13 轮的单集计数 R (双集公式的退化检验)."""
    from decycling import quenchmoment as QM
    worst = 0.0
    n_cases = 0
    for two_m in (20, 40, 60):
        for D_S in range(2, two_m - 2, 7):
            for j in range(0, min(D_S // 2, 10)):
                r1 = QM.log_R1(D_S, j, two_m)
                r2 = QM.log_R2(D_S - 2 * j, 0, 0, two_m - D_S, two_m)
                if np.isfinite(r1) and np.isfinite(r2):
                    worst = max(worst, abs(r1 - r2))
                    n_cases += 1
    _check(n_cases > 50, "用例数不足: %d" % n_cases)
    _check(worst < 1e-10, "R_2 未退化为 R: 最大差 %.3e" % worst)


def test_quenchmoment_forest_counts():
    """标号生成森林数序列 1, 2, 7, 38, 291, 2932 (Prüfer + 集合分拆)."""
    from decycling import quenchmoment as QM
    expect = {1: 1, 2: 2, 3: 7, 4: 38, 5: 291, 6: 2932}
    for s, e in expect.items():
        got = sum(1 for _ in QM.iter_forests(tuple(range(s))))
        _check(got == e, "森林数 n=%d: %d != %d" % (s, got, e))


def test_quenchmoment_P_both_diagonal():
    """S = T 时 P_both 必须精确退化为单集森林概率 (A=S, B=C=∅)."""
    from decycling import quenchmoment as QM
    d = [3, 3, 3, 2, 2, 2, 1]
    two_m = sum(d)
    for S in ((0, 1, 2, 3), (0, 2, 4, 6), (1, 3, 5)):
        both = QM.P_both(d, S, S)
        ref = 0.0
        D_S = sum(d[v] for v in S)
        for edges, deg in QM.iter_forests(S):
            w = 1.0
            for v in S:
                if deg[v] > d[v]:
                    w = 0.0
                    break
                w *= QM.falling(d[v], deg[v])
            if w == 0.0:
                continue
            lr = QM.log_R1(D_S, len(edges), two_m)
            if np.isfinite(lr):
                ref += w * math.exp(lr)
        _check(abs(both - ref) < 1e-12 * max(1.0, abs(ref)),
               "S=T=%s: P_both=%.12f != 单集=%.12f" % (S, both, ref))


def test_quenchmoment_overlap_layer_identity():
    """E[X^2|d] 的最高重叠层 (nu = k) 恰等于 E[X|d] (此时 S=T 唯一)."""
    from decycling import quenchmoment as QM
    d = [3, 3, 2, 2, 2, 1, 1]
    k = 4
    layers = QM.E_X2_by_overlap(d, k)
    e1 = QM.E_X_quenched(d, k)
    _check(abs(layers[k] - e1) < 1e-12 * max(1.0, e1),
           "nu=k 层 %.12f != E[X] %.12f" % (layers[k], e1))
    tot = sum(layers.values())
    _check(tot >= e1 ** 2 - 1e-12 * max(1.0, e1 ** 2),
           "E[X^2]=%.6f < E[X]^2=%.6f" % (tot, e1 ** 2))


def test_degcond_T2_variational_constrained():
    """T2_variational 的边数方程 (gamma+bp=b) 与巨树域单点回归."""
    from decycling import degcond as DG
    s = np.array([0.0, 0.0, 1 / 3, 1 / 3, 1 / 3])
    b = 20 / 24
    t2, gam, bp = DG.T2_variational(s, b)
    _check(np.isfinite(t2), "T2 应有限")
    _check(abs(float(np.sum(gam)) + bp - b) < 1e-9,
           "边数方程违反: %s+%s != %s" % (float(np.sum(gam)), bp, b))
    _check(abs(t2 - 1.6459) < 0.02, "T2 回归值偏移: %s" % t2)
    s2 = np.array([0.0, 0.0, 1.0])
    _, _, ok = DG.dust_T2(s2, 0.95)
    _check(ok, "全-2 尘埃 b=0.95 应可行 (巨路径极限)")


def test_popdyn_rs_distribution_damping():
    """popdyn_rs（第 16 轮口径下沉，第 17 轮固化）：分布级阻尼 + 环探测。

    锚点 1（无环区）：RR d=3, β=4 与无阻尼 bp_popdyn 一致（环 amp≈0），
    e ≈ 0.2798（第 16 轮审计与实例 BP 逐位一致值，容差 5e-3）。
    锚点 2（深环区）：ER c=10, β=8 无阻尼骑翻转环（环均值 ≈0.433，明显
    偏离不动点），popdyn_rs 自适应加阻尼后环被压到 1e-3 以下且
    e ≈ 0.4915（第 16 轮重建表值，容差 2e-2）——同时验证"环均值≠不动点"
    与自适应阻尼的恢复能力。
    """
    from decycling import cavity as cv
    r0 = cv.bp_popdyn(("rr", 3), 4.0, N=16384, relax=200, meas=30, seed=5)
    r1 = cv.popdyn_rs(("rr", 3), 4.0, N=16384, relax=200, meas=30, seed=5)
    _check(abs(r0["e"] - r1["e"]) < 5e-3,
           "无环区 popdyn_rs 与 bp_popdyn 不一致: %s vs %s" % (r0["e"],
                                                                r1["e"]))
    _check(abs(r1["e"] - 0.27981) < 5e-3,
           "RR d=3 β=4 回归值偏移: %s" % r1["e"])
    _check(r1["ring_free"], "RR d=3 β=4 不应有环")

    u0 = cv.popdyn_rs(("er", 10.0), 8.0, N=16384, relax=200, meas=30,
                      seed=5, adapt=False)
    _check(u0["ring"]["amp"] > 0.05,
           "c=10 β=8 无阻尼应骑翻转环 (amp=%s)" % u0["ring"]["amp"])
    r2 = cv.popdyn_rs(("er", 10.0), 8.0, N=16384, relax=300, meas=40,
                      seed=5, adapt=True)
    _check(r2["damped"], "c=10 β=8 自适应阻尼未启动")
    _check(r2["ring"]["amp"] < 1e-2,
           "加阻尼后环未压住 (amp=%s)" % r2["ring"]["amp"])
    _check(abs(r2["e"] - 0.4915) < 2e-2,
           "c=10 β=8 阻尼后能量回归值偏移: %s" % r2["e"])
    _check(abs(u0["e"] - r2["e"]) > 0.02,
           "环均值与不动点应显著不同: %s vs %s" % (u0["e"], r2["e"]))


# ----------------------------------------------------------------------------
# 定理 G 上确界机器 (第 21 轮: 解析梯度 / FOC 一致族 / 边界 KKT 认证)
# ----------------------------------------------------------------------------

def test_g_d_grad_vs_fd():
    """g_d_grad 闭式梯度 vs 严格内点有限差分 (第 21 轮新机器的地基).

    b' 边际精确到 1e-10; g/d 分量偏差为 FD 截断量级 (h=1e-8 时
    f''' ~ 1/x^2 主导). 曾在熵墙 (r_q=0) 处发现 SLSQP 前向差分失明
    —— 本测试锁定梯度在正则点的正确性.
    """
    from decycling import degcond as DG
    rng = np.random.default_rng(7)
    c, alpha, Q = 6.0, 0.5, 40
    pi = DG.pois_profile(c, Q)
    s = pi * (alpha / pi.sum()) * 0.98
    frac = rng.uniform(0.2, 0.8, Q + 1)
    frac[0] = 0.0
    gam, d = s * frac, s * (1 - frac)
    qv = np.arange(Q + 1, dtype=float)
    dd = float(np.dot(qv, d))
    Ed = float(np.dot(qv * (qv - 1.0), d))
    bp = min(0.25 * alpha, 0.4 * dd * dd / (2 * Ed), 0.3 * dd / 2,
             0.5 * d.sum())

    def fval(g_, d_, b_):
        ce = DG.split_entropy(g_, d_, pi)
        vg = DG.giant_rate(g_) if g_.sum() > 1e-13 else 0.0
        t2, _, ok = DG.dust_T2(d_, b_)
        if not ok:
            return -np.inf
        rr = DG.r_R(float(np.dot(qv, g_ + d_)), float(g_.sum() + b_), c)
        return ce + vg + t2 + rr

    Gg, Dg, Bg = DG.g_d_grad(gam, d, bp, pi, c)
    h = 1e-8
    worst = 0.0
    for i in range(Q + 1):
        if gam[i] > 1e-6:
            gp = gam.copy(); gp[i] += h
            gm = gam.copy(); gm[i] -= h
            fd = (fval(gp, d, bp) - fval(gm, d, bp)) / (2 * h)
            worst = max(worst, abs(fd - Gg[i]))
        if d[i] > 1e-6:
            dp = d.copy(); dp[i] += h
            dm = d.copy(); dm[i] -= h
            fd = (fval(gam, dp, bp) - fval(gam, dm, bp)) / (2 * h)
            worst = max(worst, abs(fd - Dg[i]))
    fdb = (fval(gam, d, bp + h) - fval(gam, d, bp - h)) / (2 * h)
    _check(worst < 1e-4, "g/d 分量解析梯度与 FD 偏差过大: %s" % worst)
    _check(abs(fdb - Bg) < 1e-7, "b' 边际解析与 FD 偏差过大: %s" % abs(fdb - Bg))


def test_degcond_foc_sup_c8():
    """FOC 一致族 sup (第 21 轮): c=8 α=0.6 回归锚点 + 平稳性 + 认证.

    锚点值 0.0092127 (与第 15 轮族 S 在该区的独立结果一致到 1e-6);
    构造性平稳: 显著类上 Gg=Dg=Λ (FOC 族的代数性质); 无饱和类;
    boundary_kkt_certify 正对照 PASS; 扰动候选 (b' 压 20%) 负对照 FAIL.
    """
    from decycling import degcond as DG
    c, alpha, Q = 8.0, 0.60, 40
    pi = DG.pois_profile(c, Q)
    vf, gf, df, bpf, info = DG.g_d_foc(alpha, c, Q=Q, pi=pi, n_rand=8,
                                       return_details=True)
    _check(info is not None, "FOC 求解未收敛 (c=8 α=0.6)")
    _check(abs(vf - 0.0092127) < 2e-6, "FOC 回归值偏移: %s" % vf)
    s_ = gf + df
    n_sat = int(np.sum((pi - s_) < 1e-9 * np.maximum(pi, 1e-300)))
    _check(n_sat == 0, "FOC 点不应有饱和类: %s" % n_sat)
    Gg, Dg, Bg = DG.g_d_grad(np.maximum(gf, 1e-300), np.maximum(df, 1e-300),
                             bpf, pi, c)
    # 双显著 (regular) 类上 Gg=Dg=Λ (FOC 族的代数性质); 钉死类
    # (γ_q 或 d_q 数值下溢为 0) 属认证机的渐近钉死逻辑, 不在此列
    reg = (s_ > 1e-6) & (gf > 1e-9) & (df > 1e-9)
    lam = float(np.median(Dg[reg]))
    spread = max(float(np.max(np.abs(Gg[reg] - lam))),
                 float(np.max(np.abs(Dg[reg] - lam))))
    _check(spread < 1e-4, "FOC 点边际未均衡: 展布 %s" % spread)
    _check(abs(Bg) < 1e-4, "FOC 点 b' 边际非零: %s" % Bg)
    r = DG.boundary_kkt_certify(alpha, c, x=(gf, df, bpf), n_dir=40,
                                seed=0)
    _check(r["verdict"] == "PASS",
           "FOC 点认证应 PASS: %s" % r["fail_notes"])
    r2 = DG.boundary_kkt_certify(alpha, c, x=(gf, df, bpf * 0.8),
                                 n_dir=40, seed=0)
    _check(r2["verdict"] == "FAIL", "扰动候选认证应 FAIL (负对照)")


def test_degcond_g_d_sup_ge_grid():
    """g_d_sup 不劣于 grid (安全方向; c=8 快区两锚点)."""
    from decycling import degcond as DG
    for alpha in (0.60, 0.50):
        c, Q = 8.0, 40
        pi = DG.pois_profile(c, Q)
        vg = DG.g_d(alpha, c, Q=Q, pi=pi)
        vs = DG.g_d_sup(alpha, c, Q=Q, pi=pi)
        _check(vs >= vg - 1e-12,
               "g_d_sup(%s)=%s < grid=%s (安全侧反转)" % (alpha, vs, vg))


def test_degcond_alpha_d_bracket_c3():
    """c=3 零穿越括号回归 (第 21 轮失败模式 bug 的固化).

    g_d_sup(0.87) > 0 且 g_d_sup(0.88) < 0: 曾发生 FOC 求值失败返回
    -inf 被二分当作 "g_d<=0", alpha_d 被低估 0.03 使窗口塌缩到 <1
    (l > u 硬矛盾). 本测试锁定括号两端定号.
    """
    from decycling import degcond as DG
    c, Q = 3.0, 40
    pi = DG.pois_profile(c, Q)
    v1 = DG.g_d_sup(0.87, c, Q=Q, pi=pi)
    v2 = DG.g_d_sup(0.88, c, Q=Q, pi=pi)
    _check(v1 > 0, "g_d_sup(0.87) 应 > 0: %s" % v1)
    _check(v2 < 0, "g_d_sup(0.88) 应 < 0: %s" % v2)


if __name__ == "__main__":
    sys.exit(main())
