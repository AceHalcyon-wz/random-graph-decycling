# -*- coding: utf-8 -*-
"""第 23/27 轮 · 淬火二阶矩解析化: 因子化上界的闭式构造与决定性小 n 实验.

## 数学内容 (解析化第一块基石, 第 27 轮修正定稿)
固定 (S,T), A = S∩T, B = S\\T, C = T\\S. 权积分解
    (d_v)_{g_v} = (d_v)_{deg_A v} · (e_v)_{i_v + j_v},   e_v = d_v - deg_A v
并由 (e)_{i+j} <= (e)_i (e)_j 得两副本可分解上界.

(1) 提升恒等式 (falling-factorial Vandermonde):
    对 F_A 的连通分量 Q (缩为超节点), 商森林中超节点度 g_Q 的全部
    提升 (i_v)_{v in Q}, Σi_v = g_Q 满足
        Σ_{i} Π_{v in Q} (e_v)_{i_v} = (E_Q)_{g_Q},   E_Q = Σ_{v in Q} e_v
    证: Σ_i (e)_i x^i/i! = (1+x)^e ⟹ g![x^g] Π(1+x)^{e_v} = (E_Q)_g.

(2) **引理 Q (B-中介商森林, 双类 EGF, 第 27 轮)**:
    商森林须禁 Q–Q′ 边 (A–A 边改变限制 F_A; 第 23 轮 naive 闭式漏禁,
    被暴力枚举抓出 —— 本协议第 13 处), 精确商和为无平方顶部系数
        Q_exact(F_A) = [Π_Q x_Q Π_v y_v] exp(U),
    植入级数  Â = Σ_Q x_Q E_Q (1+B̂)^{E_Q−1},
              B̂ = Σ_v y_v d_v (1+Â+B̂)^{d_v−1},
    树级数    U = V_A + V_B − Â·B̂ − ½B̂²,
              V_A = Σ_Q x_Q (1+B̂)^{E_Q},  V_B = Σ_v y_v (1+Â+B̂)^{d_v}.
    特例还原: 允许 Q–Q′ 边时退化单类级数 (引理 T′ 块和 = naive 闭式);
    naive 被加项正权包含 exact ⟹ naive >= exact 逐点成立.

因子化上界 (紧化):
    W_fact(S,T) = Σ_{F_A ∈ forests(A)} w_A(F_A) · Q_exact^S · Q_exact^T
>=  W_exact(S,T) = Σ_{F_S,F_T 相容} Π_v (d_v)_{g_v}   (逐向成立),
    w_A = Π_{v∈A} (d_v)_{deg_A v}; naive 版 (Q 用引理 T′ 块和) 仍合法但更松.

## 实验问题
比率 W_fact / W_exact 随重叠 ν = |A| 的行为 (exact 与 naive 两口径对照).
若逐层比率有界, 则因子化不丢指数率, 淬火上界归结为单森林 (定理 G 机器)
的变分问题; 若 ν 大处比率暴涨, 则须保留共享超节点耦合, 另寻机制.

## 独立验证路径 (19 节协议)
(i) Q_exact 的 EGF 闭式 vs 暴力枚举 (逐 F_A 断言, Fraction 精确);
(ii) W_exact 与 quenchmoment.P_both 的权积部分同枚举 (结构一致性);
(iii) 比率 >= 1 逐对成立 (上界性质, exact 与 naive 两口径).
"""
import itertools
import json
import os
import sys
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)

from decycling.combinatorics.quenchmoment import (  # noqa: E402
    falling, forests_by_restriction, iter_forests)
from decycling.paths import out as _out  # noqa: E402

# ---------------------------------------------------------------- 无平方多项式环
# 变量 0..nv-1; 单项式 = 位掩码 (每变量至多一次); 系数 Fraction.


def p_mul(P, Q):
    """无平方截断乘法: 掩码相交的项丢弃 (不影响顶部系数)."""
    R = {}
    for m1, c1 in P.items():
        for m2, c2 in Q.items():
            if m1 & m2:
                continue
            m = m1 | m2
            R[m] = R.get(m, Fraction(0)) + c1 * c2
    return {m: c for m, c in R.items() if c}


def p_add(P, Q, s=Fraction(1)):
    R = dict(P)
    for m, c in Q.items():
        R[m] = R.get(m, Fraction(0)) + s * c
    return {m: c for m, c in R.items() if c}


def p_pow1p(X, d):
    """(1+X)^d, d 为非负整数; d < 0 时返回零多项式 (权因子已为 0)."""
    if d < 0:
        return {}
    R = {0: Fraction(1)}
    term = {0: Fraction(1)}  # X^j
    from math import comb
    for j in range(1, d + 1):
        term = p_mul(term, X)
        if not term:
            break
        R = p_add(R, term, Fraction(comb(d, j)))
    return R


def Q_quotient_egf(marks_Q, marks_B):
    """引理 Q: 精确商和 (禁 Q–Q′ 边). marks_Q = [E_Q], marks_B = [d_v].

    返回 Fraction; 变量序: x_0..x_{q-1} (超节点), y_0..y_{b-1} (B 顶点).
    """
    q, b = len(marks_Q), len(marks_B)
    nv = q + b
    if nv == 0:
        return Fraction(1)
    if nv == 1:
        return Fraction(1)  # 单商节点: 仅空森林
    Ah, Bh = {}, {}
    for _ in range(2 * nv + 3):
        # Â = Σ_Q x_Q E_Q (1+B̂)^{E_Q−1}
        new_A = {}
        for i, E in enumerate(marks_Q):
            if E <= 0:
                continue
            t = p_mul({1 << i: Fraction(E)}, p_pow1p(Bh, E - 1))
            new_A = p_add(new_A, t)
        # B̂ = Σ_v y_v d_v (1+Â+B̂)^{d_v−1}
        new_B = {}
        AB = p_add(Ah, Bh)
        for j, dv in enumerate(marks_B):
            if dv <= 0:
                continue
            t = p_mul({1 << (q + j): Fraction(dv)}, p_pow1p(AB, dv - 1))
            new_B = p_add(new_B, t)
        if new_A == Ah and new_B == Bh:
            break
        Ah, Bh = new_A, new_B
    AB = p_add(Ah, Bh)
    VA, VB = {}, {}
    for i, E in enumerate(marks_Q):
        t = p_mul({1 << i: Fraction(1)}, p_pow1p(Bh, E))
        VA = p_add(VA, t)
    for j, dv in enumerate(marks_B):
        t = p_mul({1 << (q + j): Fraction(1)}, p_pow1p(AB, dv))
        VB = p_add(VB, t)
    # U = V_A + V_B − Â·B̂ − ½ B̂²
    U = p_add(VA, VB)
    U = p_add(U, p_mul(Ah, Bh), Fraction(-1))
    U = p_add(U, p_mul(Bh, Bh), Fraction(-1, 2))
    # F = exp(U) 截断
    F = {0: Fraction(1)}
    Uk = {0: Fraction(1)}
    from math import factorial
    for k in range(1, nv + 1):
        Uk = p_mul(Uk, U)
        if not Uk:
            break
        F = p_add(F, Uk, Fraction(1, factorial(k)))
    full = (1 << nv) - 1
    return F.get(full, Fraction(0))


# ---------------------------------------------------------------- 旧有结构 (第 23 轮)


def _components(A, edges_A):
    """F_A 的连通分量 (含孤立点). 返回 [frozenset, ...]."""
    parent = {v: v for v in A}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for e in edges_A:
        u, v = tuple(e)
        parent[find(u)] = find(v)
    comp = {}
    for v in A:
        comp.setdefault(find(v), set()).add(v)
    return [frozenset(s) for s in comp.values()]


def _marks(d, A, edges_A, B):
    """(超节点标记 [E_Q], B 顶点标记 [d_v])."""
    comps = _components(A, edges_A)
    marks_Q = []
    for Q in comps:
        E_Q = sum(d[v] - sum(1 for e in edges_A if v in e) for v in Q)
        marks_Q.append(E_Q)
    return marks_Q, [d[v] for v in B]


def Q_quotient_naive(d, A, edges_A, B):
    """naive 闭式 (允许 Q–Q′ 边): 引理 T′ 在商节点集 (分量 ∪ B) 上的块和."""
    marks_Q, marks_B = _marks(d, A, edges_A, B)
    marks = marks_Q + marks_B
    qq = len(marks)
    if qq == 1:
        return 1.0
    prod = 1.0
    for m_ in marks:
        prod *= m_
    if prod == 0.0:
        return 0.0
    M = sum(m_ - 1 for m_ in marks)
    if M < qq - 2:
        return 0.0
    return float(prod * falling(M, qq - 2))


def Q_quotient_exact(d, A, edges_A, B):
    """引理 Q 闭式 (禁 Q–Q′ 边), 返回 Fraction.

    可行性守门: 任一 e_v = d_v − deg_A v < 0 (F_A 超出度预算) 时 Q := 0;
    提升 Vandermonde 仅对 e_v ≥ 0 成立, 不可只判 E_Q = Σe_v ≥ 0.
    """
    for v in A:
        deg_A = sum(1 for e in edges_A if v in e)
        if deg_A > d[v]:
            return Fraction(0)
    marks_Q, marks_B = _marks(d, A, edges_A, B)
    return Q_quotient_egf(marks_Q, marks_B)


def Q_quotient_brute(d, S, A, edges_A):
    """Q_S(F_A) 暴力: Σ_{F_S: F_S|_A = F_A} Π_{v∈A}(e_v)_{i_v} Π_{v∈B}(d_v)_{g_v}."""
    B = sorted(set(S) - set(A))
    Asf = frozenset(A)
    tot = 0.0
    for edges, deg in iter_forests(tuple(sorted(S))):
        if frozenset(e for e in edges if e <= Asf) != edges_A:
            continue
        w = 1.0
        for v in A:
            deg_A = sum(1 for e in edges_A if v in e)
            e_v = d[v] - deg_A
            i_v = deg[v] - deg_A
            if i_v > e_v:
                w = 0.0
                break
            w *= falling(e_v, i_v)
        if w == 0.0:
            continue
        for v in B:
            if deg[v] > d[v]:
                w = 0.0
                break
            w *= falling(d[v], deg[v])
        tot += w
    return tot


def W_exact(d, S, T):
    """Σ_{F_S,F_T 相容} Π_v (d_v)_{g_v} (R2 置 1 的纯权积; 与 P_both 同枚举)."""
    S, T = set(S), set(T)
    A, B, C = S & T, S - T, T - S
    Asf = frozenset(A)
    grpT = forests_by_restriction(tuple(sorted(T)), Asf)
    tot = 0.0
    for edges_S, degS in iter_forests(tuple(sorted(S))):
        key = frozenset(e for e in edges_S if e <= Asf)
        for edges_T, degT in grpT.get(key, ()):
            w = 1.0
            for v in A:
                deg_A = sum(1 for e in edges_S if v in e and e <= Asf)
                g = degS[v] + degT[v] - deg_A
                if g > d[v]:
                    w = 0.0
                    break
                w *= falling(d[v], g)
            if w == 0.0:
                continue
            for v in B:
                if degS[v] > d[v]:
                    w = 0.0
                    break
                w *= falling(d[v], degS[v])
            if w == 0.0:
                continue
            for v in C:
                if degT[v] > d[v]:
                    w = 0.0
                    break
                w *= falling(d[v], degT[v])
            tot += w
    return tot


def W_fact(d, S, T, qfun):
    """因子化上界 Σ_{F_A} w_A · Q_S · Q_T (Q 由 qfun 给出)."""
    S, T = set(S), set(T)
    A, B, C = S & T, S - T, T - S
    tot = 0.0
    for edges_A, degA in iter_forests(tuple(sorted(A))):
        wA = 1.0
        for v in A:
            if degA[v] > d[v]:
                wA = 0.0
                break
            wA *= falling(d[v], degA[v])
        if wA == 0.0:
            continue
        qs = qfun(d, A, edges_A, sorted(B))
        qc = qfun(d, A, edges_A, sorted(C))
        tot += wA * float(qs) * float(qc)
    return tot


def verify_egf(d, S, A, n_checks, bad):
    """独立验证: 逐 F_A 断言 引理Q(EGF) == 暴力."""
    for edges_A, degA in iter_forests(tuple(sorted(A))):
        qe = float(Q_quotient_exact(d, A, edges_A, sorted(set(S) - set(A))))
        qb = Q_quotient_brute(d, S, A, edges_A)
        n_checks += 1
        if abs(qe - qb) > 1e-9 * max(1.0, abs(qb)):
            bad += 1
            print(f"    失配: S={sorted(S)} A={sorted(A)} F_A={sorted(map(tuple, edges_A))}"
                  f" egf={qe} brute={qb}")
    return n_checks, bad


def run_case(d, k, tag, verify_all=True, verify_cap=200):
    n = len(d)
    layers = {}   # nu -> [sum_exact, sum_fact_exact, sum_fact_naive, n_pairs, max_r_e, max_r_n]
    n_checks, bad = 0, 0
    pairs = itertools.combinations(range(n), k)
    pair_list = [(S, T) for S in pairs for T in itertools.combinations(range(n), k)]
    for idx, (S, T) in enumerate(pair_list):
        nu = len(set(S) & set(T))
        we = W_exact(d, S, T)
        wf_e = W_fact(d, S, T, Q_quotient_exact)
        wf_n = W_fact(d, S, T, Q_quotient_naive)
        L = layers.setdefault(nu, [0.0, 0.0, 0.0, 0, 0.0, 0.0])
        L[0] += we
        L[1] += wf_e
        L[2] += wf_n
        L[3] += 1
        if we > 0:
            r_e, r_n = wf_e / we, wf_n / we
            assert r_e >= 1.0 - 1e-9, f"exact 上界性质破坏: {S},{T} ratio={r_e}"
            assert r_n >= 1.0 - 1e-9, f"naive 上界性质破坏: {S},{T} ratio={r_n}"
            L[4] = max(L[4], r_e)
            L[5] = max(L[5], r_n)
        if verify_all or idx < verify_cap:
            n_checks, bad = verify_egf(d, S, set(S) & set(T), n_checks, bad)
    print(f"[{tag}] n={n} k={k}: 引理Q EGF vs 暴力断言 {n_checks} 例, 失配 {bad}")
    assert bad == 0
    rows = []
    for nu in sorted(layers):
        se, sfe, sfn, np_, mxe, mxn = layers[nu]
        rows.append(dict(nu=nu, sum_exact=se, sum_fact_exact=sfe,
                         sum_fact_naive=sfn, n_pairs=np_,
                         layer_ratio_exact=(sfe / se if se > 0 else None),
                         layer_ratio_naive=(sfn / se if se > 0 else None),
                         max_pair_ratio_exact=mxe, max_pair_ratio_naive=mxn))
        print(f"  nu={nu}: 层比率 exact={sfe / se if se > 0 else float('nan'):.4f} "
              f"naive={sfn / se if se > 0 else float('nan'):.4f}  "
              f"最大逐对 exact={mxe:.4f} naive={mxn:.4f} (对数={np_})")
    return rows


def main():
    results = {}
    # 正则型度序列 (2-核风味), n=7 k=4 全枚举, 引理 Q 全量断言
    results["n7_k4_d3"] = run_case([3] * 7, 4, "n7 k4 d=3")
    # 混合度序列 (Poisson 截断风味)
    results["n7_k4_mix"] = run_case([2, 2, 3, 3, 4, 4, 5], 4, "n7 k4 mix")
    # n=8 大一点, 看比率随 n 的趋势 (EGF 验证抽前 200 对)
    results["n8_k5_d3"] = run_case([3] * 8, 5, "n8 k5 d=3",
                                   verify_all=False, verify_cap=200)
    path = _out("secondmoment", "quench_factor_bound.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=1)
    print("->", path)


if __name__ == "__main__":
    main()
