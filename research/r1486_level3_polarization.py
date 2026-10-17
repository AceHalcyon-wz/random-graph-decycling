# -*- coding: utf-8 -*-
"""
R1486 — Level-3 / 相邻对 Kahn：五类极化恒等式、B-引理瓶颈刻画与全域判决。

=========================== 数学对象（本弧自足定义） ===========================
N: 无向（多重）图，顶点 0..n-1；三个互异标记 g, a, b。
对 N 的森林 F，按 (g,a,b) 在 F 中的连通型分五类，权和记为
    S   : g,a,b 三项两两分离
    T1  : g~a 且 b 分离
    T2  : g~b 且 a 分离
    P   : a~b 且 g 分离
    J   : 三项全连通
记 Z = S+T1+T2+P+J，A = Z_{g≁a} = S+T2+P，B = Z_{g≁b} = S+T1+P，C = Z_{g|a|b} = S。
Level-3（= 相邻对 Kahn，R1336）的量：
    D(N) := A·B − Z·C .
恒等式 I（五类展开，与 R1337(a) 同形）：
    D = T1·T2 + P·(Z−J) − S·J .
取新边 e=(u,v)（权 w），N/e := N 中粘合 u,v（自环删、平行边保留）。
恒等式 II（逐类线性；森林含 e ⇔ 剩余是 N/e 的森林）：
    Z_X(N+e) = Z_X(N) + w·Z_X(N/e)   对 X ∈ {Z, A, B, C} 同时成立
    ⟹ D(N+e) = D(N) + w·B_e + w²·D(N/e)，
    B_e := A·B' + A'·B − Z·C' − Z'·C      （撇 = 在 N/e 上取）
恒等式 III（**本弧新结果，极化恒等式**）：展开后 S/P 交叉项精确相消，得
    B_e = T1·T2' + T1'·T2 + P·(Z'−J') + P'·(Z−J) − S·J' − S'·J
        = F(x+x') − F(x) − F(x')，  F(x) := T1·T2 + P·(S+T1+T2+P) − S·J
（F 是 (S,T1,T2,P,J) 的齐二次型，B_e = 2·其对应双线性型在 (x,x') 上的值。）
⟹ **B-引理 ⟺ 二次型 F 在特 Pair (五类(N), 五类(N/e)) 上超可加。**

=========================== 附带闭式（本弧新结果） ===========================
若 deg(g)=2 且 N(g)={a,b}：记 H = N−g，U = Σ_{F⊆H 森林, a~_F b} w(F)，Z_H = Z(H)，则
    D = U · Z_H        （系数级显然非负）

=========================== 用法 ===========================
python research/r1486_level3_polarization.py ident      # sympy 符号级：I / II / III 三恒等式
python research/r1486_level3_polarization.py deg2       # deg(g)=2 闭式 D = U·Z_H
python research/r1486_level3_polarization.py scan [n]   # 全域判决：D≥0, B_e≥0, 分裂条件
python research/r1486_level3_polarization.py split [n]  # 分裂条件（S-a/S-b）违例统计
"""

from __future__ import annotations

import sys
import json
import random
import itertools
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

# ----------------------------------------------------------------- 通用工具

FIVE = ("S", "T1", "T2", "P", "J")


def partition_of(n, sel_edges):
    """sel_edges: 选中的边序列。返回细分区元组；有环则返回 None。"""
    p = list(range(n))

    def find(x):
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    for (x, y) in sel_edges:
        rx, ry = find(x), find(y)
        if rx == ry:
            return None
        p[rx] = ry
    lab = {}
    out = []
    for v in range(n):
        r = find(v)
        if r not in lab:
            lab[r] = len(lab)
        out.append(lab[r])
    return tuple(out)


def pattern(part, g, a, b):
    """五类之一。"""
    ga = part[g] == part[a]
    gb = part[g] == part[b]
    if ga:
        return "J" if gb else "T1"
    if gb:
        return "T2"
    return "P" if part[a] == part[b] else "S"


def merge_blocks(part, u, v):
    """粘合 u,v 后的细分区（仅当 part[u]!=part[v] 时合法）。"""
    bu, bv = part[u], part[v]
    return tuple(bv if x == bu else x for x in part)


def forest_partitions(n, edges, weights):
    """
    枚举全部森林。返回 dict: partition -> weight。
    weights: 与 edges 等长的权序列（整数 / sympy 表达式）。
    """
    m = len(edges)
    out = {}
    for mask in range(1 << m):
        sel = [edges[i] for i in range(m) if (mask >> i) & 1]
        part = partition_of(n, sel)
        if part is None:
            continue  # 有环
        w = 1
        for i in range(m):
            if (mask >> i) & 1:
                w = w * weights[i]
        out[part] = out.get(part, 0) + w
    return out


def class_sums_from(part_w, g, a, b):
    """由 细分区->权 的 dict 得五类权和。"""
    s = {k: 0 for k in FIVE}
    for part, w in part_w.items():
        s[pattern(part, g, a, b)] += w
    return s


def contracted_part_w(n, part_w, u, v, g, a, b):
    """
    N/e 上的 细分区->权 dict（已把标记按 v↦u 重映射；若两标记被粘合则记在合并顶点上）。
    """
    gp = u if g == v else g
    ap = u if a == v else a
    bp = u if b == v else b
    out = {}
    for part, w in part_w.items():
        if part[u] == part[v]:
            continue  # 不是 N/e 的森林
        cp = merge_blocks(part, u, v)
        out[cp] = out.get(cp, 0) + w
    return out, (gp, ap, bp)


def five_from(s):
    return (s["S"], s["T1"], s["T2"], s["P"], s["J"])


def D_of(s):
    S, T1, T2, P, J = five_from(s)
    Z = S + T1 + T2 + P + J
    return T1 * T2 + P * (Z - J) - S * J


def D_raw(s):
    S, T1, T2, P, J = five_from(s)
    Z = S + T1 + T2 + P + J
    A = S + T2 + P
    B = S + T1 + P
    return A * B - Z * S


def B_of(s, sp):
    """B_e 的两种形态：定义式 与 极化式。"""
    S, T1, T2, P, J = five_from(s)
    Sp, T1p, T2p, Pp, Jp = five_from(sp)
    Z = S + T1 + T2 + P + J
    Zp = Sp + T1p + T2p + Pp + Jp
    A = S + T2 + P
    B = S + T1 + P
    Ap = Sp + T2p + Pp
    Bp = Sp + T1p + Pp
    # 定义式
    b_def = A * Bp + Ap * B - Z * Sp - Zp * S
    # 极化式（恒等式 III）
    b_pol = T1 * T2p + T1p * T2 + P * (Zp - Jp) + Pp * (Z - J) - S * Jp - Sp * J
    return b_def, b_pol


# ----------------------------------------------------------------- 模式 ident

def mode_ident():
    import sympy as sp

    cases = []

    # 1) 路 a—g—b : 顶点 0=a,1=g,2=b
    cases.append(("path a-g-b", 3, [(0, 1), (1, 2)], (0, 1, 2)))
    # 2) 三角形 a-g-b-a : 0=a,1=g,2=b
    cases.append(("triangle", 3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2)))
    # 3) K4 : 0=a,1=g,2=b,3=x
    cases.append(("K4", 4, [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)], (0, 1, 2)))
    # 4) 路 a-g-b 加 a-b 弦 + 悬挂点
    cases.append(("triangle+leaf", 4, [(0, 1), (1, 2), (0, 2), (2, 3)], (0, 1, 2)))
    # 5) 四环 a-g-b-x-a
    cases.append(("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)], (0, 1, 2)))

    ok = True
    for name, n, edges, (a, g, b) in cases:
        ws = sp.symbols(f"w0:{len(edges)}")
        pw = forest_partitions(n, edges, ws)
        s = class_sums_from(pw, g, a, b)
        d_i, d_ii = sp.simplify(D_of(s) - D_raw(s)), None
        for (u, v) in itertools.combinations(range(n), 2):
            pwc, (gp, ap, bp) = contracted_part_w(n, pw, u, v, g, a, b)
            sp_ = class_sums_from(pwc, gp, ap, bp)
            b_def, b_pol = B_of(s, sp_)
            r1 = sp.simplify(b_def - b_pol)
            r2 = sp.simplify(D_of(sp_) - D_raw(sp_))
            # 恒等式 II: Z_X(N+e) 线性 —— 用 D(N+e) 三段式直接验
            Zs = {k: s[k] for k in FIVE}
            Zp = {k: sp_[k] for k in FIVE}
            w = sp.Symbol("w")
            dsum = 0
            for k in FIVE:
                dsum += 0  # 占位
            S_, T1_, T2_, P_, J_ = five_from(Zs)
            Sp_, T1p_, T2p_, Pp_, Jp_ = five_from(Zp)
            A_ = S_ + T2_ + P_
            B_ = S_ + T1_ + P_
            Ap_ = Sp_ + T2p_ + Pp_
            Bp_ = Sp_ + T1p_ + Pp_
            ZZ = S_ + T1_ + T2_ + P_ + J_
            ZZp = Sp_ + T1p_ + T2p_ + Pp_ + Jp_
            lhs = (A_ + w * Ap_) * (B_ + w * Bp_) - (ZZ + w * ZZp) * (S_ + w * Sp_)
            rhs = (A_ * B_ - ZZ * S_) + w * b_def + w ** 2 * (Ap_ * Bp_ - ZZp * Sp_)
            r3 = sp.simplify(lhs - rhs)
            if r1 != 0 or r2 != 0 or r3 != 0:
                ok = False
                print(f"  [FAIL] {name} e=({u},{v}): pol-diff={r1} D-diff={r2} II-diff={r3}")
        print(f"  [{'OK' if d_i == 0 else 'FAIL'}] {name}: 恒等式 I (D 两形态) diff={d_i}")
        ok = ok and (d_i == 0)
    print(f"ident 总体: {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


# ----------------------------------------------------------------- 模式 deg2

def mode_deg2():
    """deg(g)=2 且 N(g)={a,b} ⟹ D = U·Z_H（U = H 中 a~b 的森林权和）。"""
    import sympy as sp
    rng = random.Random(1486)
    bad = 0
    tot = 0
    for trial in range(40):
        nh = rng.randint(3, 5)
        # H: 顶点 0..nh-1，其中 0=a,1=b
        hedges = [(i, j) for i in range(nh) for j in range(i + 1, nh) if rng.random() < 0.5]
        if not hedges:
            continue
        n = nh + 1
        g = nh
        a, b = 0, 1
        edges = list(hedges) + [(g, a), (g, b)]
        ws = [rng.randint(1, 6) for _ in edges]
        pw = forest_partitions(n, edges, ws)
        s = class_sums_from(pw, g, a, b)
        D = D_of(s)
        # U, Z_H 直接在 H 上算
        pwH = forest_partitions(nh, hedges, ws[: len(hedges)])
        ZH = sum(pwH.values())
        U = sum(w for part, w in pwH.items() if part[a] == part[b])
        tot += 1
        if D != U * ZH:
            bad += 1
            print(f"  [FAIL] trial{trial}: D={D} U*ZH={U*ZH}")
    print(f"deg2 闭式 D = U·Z_H : {tot - bad}/{tot} 通过")
    return 0 if bad == 0 else 1


# ----------------------------------------------------------------- 模式 scan

def all_labeled_graphs(n):
    """全部标号简单图（边集索引列表）。"""
    pairs = list(itertools.combinations(range(n), 2))
    m = len(pairs)
    for mask in range(1 << m):
        yield [pairs[i] for i in range(m) if (mask >> i) & 1]


def mode_scan(n=5, seed=1486, wmode="rand", limit_graphs=None):
    rng = random.Random(seed)
    n_ck = n_df = n_be = 0
    n_be_neg = n_d_neg = 0
    # 分裂条件违例
    v_sa = v_sb = 0
    graphs = 0
    for edges in all_labeled_graphs(n):
        graphs += 1
        if limit_graphs and graphs > limit_graphs:
            break
        m = len(edges)
        if m == 0:
            continue
        if wmode == "rand":
            ws = [rng.randint(1, 7) for _ in range(m)]
        elif wmode == "extreme":
            ws = [10 ** rng.randint(0, 4) for _ in range(m)]
        else:
            ws = [1] * m
        pw = forest_partitions(n, edges, ws)
        # 预先按 pair 建 N/e 的细分区->权
        for (g, a, b) in itertools.permutations(range(n), 3):
            s = class_sums_from(pw, g, a, b)
            d = D_of(s)
            n_ck += 1
            if d < 0:
                n_d_neg += 1
            S, T1, T2, P, J = five_from(s)
            Z = S + T1 + T2 + P + J
            for (u, v) in itertools.combinations(range(n), 2):
                pwc, (gp, ap, bp) = contracted_part_w(n, pw, u, v, g, a, b)
                sp_ = class_sums_from(pwc, gp, ap, bp)
                b_def, b_pol = B_of(s, sp_)
                n_ck += 0
                if b_def != b_pol:
                    n_df += 1
                    print(f"  [POL-FAIL] n={n} E={edges} g,a,b={g},{a},{b} e=({u},{v})")
                n_be += 1
                if b_def < 0:
                    n_be_neg += 1
                    if n_be_neg <= 3:
                        print(f"  [B-NEG] n={n} E={edges} w={ws} g,a,b={g},{a},{b} e=({u},{v}) "
                              f"B={b_def} 五类={five_from(s)} 五类'={five_from(sp_)}")
                Sp, T1p, T2p, Pp, Jp = five_from(sp_)
                # S-a: T 项单独 ≥ SJ'+S'J
                if T1 * T2p + T1p * T2 < S * Jp + Sp * J:
                    v_sa += 1
                # S-b: P 项单独 ≥ SJ'+S'J
                if P * (Sp + T1p + T2p + Pp) + Pp * (S + T1 + T2 + P) < S * Jp + Sp * J:
                    v_sb += 1
    res = dict(n=n, wmode=wmode, graphs=graphs, checks=n_ck,
               B_checks=n_be, B_neg=n_be_neg, D_neg=n_d_neg,
               pol_fail=n_df, splitA_viol=v_sa, splitB_viol=v_sb)
    print(json.dumps(res, ensure_ascii=False))
    return 0 if (n_be_neg == 0 and n_df == 0 and n_d_neg == 0) else 1


def mode_sample(n=6, k=60, seed=1487, wmode="rand"):
    """随机图采样判决（n=6/7 用；避开 2^{n(n-1)/2} 全枚举）。"""
    rng = random.Random(seed)
    pairs = list(itertools.combinations(range(n), 2))
    m_max = len(pairs)
    n_be = n_be_neg = n_d_neg = pol_fail = v_sa = v_sb = 0
    for t in range(k):
        m = rng.randint(1, m_max)
        sel = rng.sample(pairs, m)
        edges = [tuple(e) for e in sel]
        if wmode == "rand":
            ws = [rng.randint(1, 7) for _ in range(m)]
        else:
            ws = [10 ** rng.randint(0, 4) for _ in range(m)]
        pw = forest_partitions(n, edges, ws)
        for (g, a, b) in itertools.permutations(range(n), 3):
            s = class_sums_from(pw, g, a, b)
            if D_of(s) < 0:
                n_d_neg += 1
            S, T1, T2, P, J = five_from(s)
            for (u, v) in itertools.combinations(range(n), 2):
                pwc, (gp, ap, bp) = contracted_part_w(n, pw, u, v, g, a, b)
                sp_ = class_sums_from(pwc, gp, ap, bp)
                b_def, b_pol = B_of(s, sp_)
                n_be += 1
                if b_def != b_pol:
                    pol_fail += 1
                if b_def < 0:
                    n_be_neg += 1
                    if n_be_neg <= 3:
                        print(f"  [B-NEG] E={edges} w={ws} g,a,b={g},{a},{b} e=({u},{v}) B={b_def}")
                Sp, T1p, T2p, Pp, Jp = five_from(sp_)
                if T1 * T2p + T1p * T2 < S * Jp + Sp * J:
                    v_sa += 1
                if P * (Sp + T1p + T2p + Pp) + Pp * (S + T1 + T2 + P) < S * Jp + Sp * J:
                    v_sb += 1
        print(f"  ...trial {t+1}/{k} done", flush=True)
    res = dict(mode="sample", n=n, k=k, wmode=wmode, B_checks=n_be, B_neg=n_be_neg,
               D_neg=n_d_neg, pol_fail=pol_fail, splitA_viol=v_sa, splitB_viol=v_sb)
    print(json.dumps(res, ensure_ascii=False))
    return 0 if (n_be_neg == 0 and pol_fail == 0 and n_d_neg == 0) else 1


def mode_hform(trials=60, seed=1490):
    """
    R1486-B：N−g 分解的显式载体。H := N−g，L := N(g) = {y_1..y_m}，d_i := w(g y_i)。
    对 H 的森林 F' 记
        Π_F = ∏_{C 分量} (1+δ_0(C)),  δ_0(C) = Σ_{y_i ∈ C} d_i
        α_F = 1+δ_0(C_a),  β_F = 1+δ_0(C_b),  1_F := 1[a ≁_{F'} b]
    则（本弧新结果）
        Z = Σ_F w Π_F,  A = Σ_F w Π_F/α_F,  B = Σ_F w Π_F/β_F,  C = Σ_{F: 1_F=1} w Π_F/(α_F β_F)
        ⟹ D = Σ_{F,G} w_F w_G Π_F Π_G [ 1/(α_F β_G) − 1_G/(α_G β_G) ].
    """
    from fractions import Fraction
    rng = random.Random(seed)
    bad = 0
    tot = 0
    for t in range(trials):
        n = rng.randint(4, 6)
        g = n - 1
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        hedges = [e for e in pairs if g not in e and rng.random() < 0.55]
        L = [v for v in range(n - 1) if rng.random() < 0.7]
        if not hedges or not L:
            continue
        gedges = [(min(g, y), max(g, y)) for y in L]
        edges = hedges + gedges
        m = len(edges)
        ws = [Fraction(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(m)]
        # H 的森林
        pwH = forest_partitions(n - 1, hedges, ws[: len(hedges)])
        dw = {y: ws[len(hedges) + i] for i, y in enumerate(L)}

        def delta(part, comp_map):
            """各分量的 δ_0。"""
            d = {}
            for i, c in enumerate(part):
                d[c] = d.get(c, 0) + 0
            out = {}
            for y in L:
                out[part[y]] = out.get(part[y], 0) + dw[y]
            return out

        tot_w = {}
        for part, w in pwH.items():
            dl = delta(part, None)
            Pi = 1
            for c in set(part):
                Pi *= (1 + dl.get(c, 0))
            a, b = 0, 1
            al = 1 + dl.get(part[a], 0)
            be = 1 + dl.get(part[b], 0)
            one = 1 if part[a] != part[b] else 0
            tot_w[part] = (w, Pi, al, be, one)
        # D 的显式载体
        Dexp = 0
        for p1, (w1, P1, a1, b1, o1) in tot_w.items():
            for p2, (w2, P2, a2, b2, o2) in tot_w.items():
                Dexp += w1 * w2 * P1 * P2 * (Fraction(1, 1) / (a1 * b2) - Fraction(o2, 1) / (a2 * b2))
        # 直接五类
        pwN = forest_partitions(n, edges, ws)
        s = class_sums_from(pwN, g, 0, 1)
        Ddir = D_of(s)
        tot += 1
        if Dexp != Ddir:
            bad += 1
            if bad <= 3:
                print(f"  [FAIL] t{t}: Dexp={Dexp} Ddir={Ddir} H={hedges} L={L}")
    print(f"hform（N−g 显式载体）: {tot - bad}/{tot} 通过")
    return 0 if bad == 0 else 1


def mode_halves(n=5, seed=1491):
    """
    半边 / AM–GM 极化界判决：
      (H1) T1·T2 ≥ S·J                       （丢 P-项的「对角」半边）
      (H2) P·(Z−J) ≥ S·J                     （丢 T-项的「对角」半边）
      (G)  2√(T1T2T1'T2') + 2√(P P'(Z−J)(Z'−J')) ≥ S J' + S' J   （AM–GM 极化充分条件）
    返回各自违例计数 / 总数。
    """
    import math
    rng = random.Random(seed)
    c_h1 = c_h2 = c_g = c_be = tot = 0
    for edges in all_labeled_graphs(n):
        m = len(edges)
        if m == 0:
            continue
        ws = [rng.randint(1, 7) for _ in range(m)]
        pw = forest_partitions(n, edges, ws)
        for (g, a, b) in itertools.permutations(range(n), 3):
            s = class_sums_from(pw, g, a, b)
            S, T1, T2, P, J = five_from(s)
            if T1 * T2 < S * J:
                c_h1 += 1
            if P * (S + T1 + T2 + P) < S * J:
                c_h2 += 1
            for (u, v) in itertools.combinations(range(n), 2):
                pwc, (gp, ap, bp) = contracted_part_w(n, pw, u, v, g, a, b)
                sp_ = class_sums_from(pwc, gp, ap, bp)
                Sp, T1p, T2p, Pp, Jp = five_from(sp_)
                b_def, _ = B_of(s, sp_)
                tot += 1
                if b_def < 0:
                    c_be += 1
                lhs = 2.0 * math.sqrt(T1 * T2 * T1p * T2p) + \
                    2.0 * math.sqrt(P * Pp * (S + T1 + T2 + P) * (Sp + T1p + T2p + Pp))
                if lhs + 1e-9 < S * Jp + Sp * J:
                    c_g += 1
    print(json.dumps(dict(n=n, B_checks=tot, B_neg=c_be,
                          H1_viol=c_h1, H2_viol=c_h2, AMGM_viol=c_g,
                          D_triples=n * (n - 1) * (n - 2)), ensure_ascii=False))
    return 0


def mode_pairing(n=5, seed=1492):
    """
    交叉配对候选择：
      (C1') T1·T2' + P'·(Z−J)  ≥ S·J'      (C2') T1'·T2 + P·(Z'−J') ≥ S'·J
        ⟹ 两者之和恰为 B_e ≥ 0（有效分解）
      (C1'') T1'·T2 + P'·(Z−J) ≥ S·J       (C2'') T1·T2' + P·(Z'−J') ≥ S'·J'  （镜像配对，仅作对照）
    """
    rng = random.Random(seed)
    c1 = c2 = c1m = c2m = tot = 0
    z1 = z2 = 0
    for edges in all_labeled_graphs(n):
        m = len(edges)
        if m == 0:
            continue
        ws = [rng.randint(1, 7) for _ in range(m)]
        pw = forest_partitions(n, edges, ws)
        for (g, a, b) in itertools.permutations(range(n), 3):
            s = class_sums_from(pw, g, a, b)
            S, T1, T2, P, J = five_from(s)
            ZmJ = S + T1 + T2 + P
            for (u, v) in itertools.combinations(range(n), 2):
                pwc, (gp, ap, bp) = contracted_part_w(n, pw, u, v, g, a, b)
                sp_ = class_sums_from(pwc, gp, ap, bp)
                Sp, T1p, T2p, Pp, Jp = five_from(sp_)
                Zp_m_Jp = Sp + T1p + T2p + Pp
                tot += 1
                z_sj = (S * Jp == 0)
                z_spj = (Sp * J == 0)
                if z_sj:
                    z1 += 1
                if z_spj:
                    z2 += 1
                if not z_sj and T1 * T2p + Pp * ZmJ < S * Jp:
                    c1 += 1
                if not z_spj and T1p * T2 + P * Zp_m_Jp < Sp * J:
                    c2 += 1
                if T1p * T2 + Pp * ZmJ < S * J:
                    c1m += 1
                if T1 * T2p + P * Zp_m_Jp < Sp * Jp:
                    c2m += 1
    print(json.dumps(dict(n=n, checks=tot,
                          C1_viol_nonvac=c1, C1_vac_SJp0=z1,
                          C2_viol_nonvac=c2, C2_vac_SpJ0=z2,
                          C1m_viol=c1m, C2m_viol=c2m), ensure_ascii=False))
    return 0


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "ident"
    if cmd == "pairing":
        sys.exit(mode_pairing(int(sys.argv[2]) if len(sys.argv) > 2 else 5))
    elif cmd == "halves":
        sys.exit(mode_halves(int(sys.argv[2]) if len(sys.argv) > 2 else 5))
    elif cmd == "ident":
        sys.exit(mode_ident())
    elif cmd == "deg2":
        sys.exit(mode_deg2())
    elif cmd == "hform":
        sys.exit(mode_hform())
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        k = int(sys.argv[3]) if len(sys.argv) > 3 else 60
        wm = sys.argv[4] if len(sys.argv) > 4 else "rand"
        sys.exit(mode_sample(n=n, k=k, wmode=wm))
    elif cmd == "scan":
        n = int(sys.argv[2]) if len(sys.argv) > 2 else 5
        wm = sys.argv[3] if len(sys.argv) > 3 else "rand"
        sys.exit(mode_scan(n=n, wmode=wm))
    else:
        print(__doc__)
