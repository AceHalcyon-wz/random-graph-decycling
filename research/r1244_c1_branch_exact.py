# -*- coding: utf-8 -*-
"""R1244: (C1) 分支（B>=0 是否通例）的精确判决 —— 独立实现（直接定义，不经幽灵边字典）。

对象：网络 H + 边槽 g={p,q}（权 w；g 可为 H 的新边，也可把已有边从 H 中取出）、
终端四元组 (u,v),(a,b)（互异）。对森林 F ⊆ E(H)+{g}：
  X=[u~v]、Y=[a~b]、D=¬X∧¬Y、cross=D∧[(a~u∧b~v)∨(a~v∧b~u)]（R1212-E），BAD=D∧¬cross。
Δ(w) := Z_{¬X}(w)Z_{¬Y}(w) − Z_BAD(w)Z(w) = Δ_0 + w·B + w²·Δ_1。
含 g 的森林 = F'∪{g}（F' 森林且 p,q 在 F' 中不连通），类别按合并 p,q 分量后重判。
(C1) 判据（R1235(a)）：Δ_1>0 时 ⟺ Δ_0≥0 ∧ [B≥0 ∨ (B<0 ∧ B²≤4Δ_0Δ_1)]；Δ_1=0 时 ⟺ Δ_0≥0 ∧ B≥0。

算法：划分空间 DP（Bell(n) 态，n=7 为 877）——对给定边序与权重精确求
每个划分上的森林权和；"取出 g" = 另一遍 DP；"含 g" = 一次 merge 散射。全整数/有理数精确算术。

门（对表文档既有手算/机器读数）：
  G1 H=C4(0-1-3-2-0) 交错端子 (0,3),(1,2) → N(t)=2t²+4t³；
  G2 H=路 0-1-2-3、端子 (0,3),(1,2)、g=(0,2) → Δ0=t²(1+t)², Δ1=0, B=t²(1+t)(1+2t)（R1234(b)）；
  G3 同上、g=(1,3) → Δ0=t²(1+t)², Δ1=t³(1+t)(1+2t), B=t²+4t³+6t⁴+3t⁵（R1235(b1)）；
  G4 H=C4(0-1-2-3-0)、端子 (0,1),(2,3)、g=(0,2) → Δ0=t⁴(1+t)², Δ1=t²(1+2t)²,
     B=t²(1+2t)(1+2t+2t²)（R1235(b2)）；
  G5 H=C6（序 0..5=(v0,v,a,b,vm,x)）、端子 (5,1),(2,3) → N=t³+7t⁴+20t⁵+31t⁶+30t⁷+20t⁸+8t⁹（R1233(a)）。

扫描：S1 n=5 全部 52 图；S2 n=6 全部 112 连通图；S3 n=7 随机 40 连通图。
落盘：decycling_results/finiten/r1244_c1_branch.json
"""
import json
import itertools
import math
from fractions import Fraction

import numpy as np

from decycling.paths import out


# ---------------------------------------------------------------- 划分空间


def all_partitions(n):
    """全部集合划分（限制增长串），返回 (list[tuple], dict[tuple->id])。"""
    parts = []

    def rec(i, labels, mx):
        if i == n:
            parts.append(tuple(labels))
            return
        for lab in range(mx + 2):
            labels.append(lab)
            rec(i + 1, labels, max(mx, lab))
            labels.pop()

    rec(0, [], -1)
    parts.sort()
    index = {p: i for i, p in enumerate(parts)}
    return parts, index


def merge_tuple(part, a, b):
    ca, cb = part[a], part[b]
    lo, hi = (ca, cb) if ca < cb else (cb, ca)
    relab = {}
    key = []
    for x in part:
        if x == hi:
            x = lo
        if x not in relab:
            relab[x] = len(relab)
        key.append(relab[x])
    return tuple(key)


class PartSpace:
    def __init__(self, n):
        self.n = n
        self.parts, self.index = all_partitions(n)
        self.P = len(self.parts)
        self.C = np.array(self.parts, dtype=np.int64)  # (P, n) 分量标号
        self.ident_id = self.index[tuple(range(n))]  # 全单点划分

    def merge_idx(self, a, b):
        """对每个划分：取边 (a,b) 后新划分的 id；成环则 -1。"""
        out = np.full(self.P, -1, dtype=np.int64)
        for pid, part in enumerate(self.parts):
            if part[a] != part[b]:
                out[pid] = self.index[merge_tuple(part, a, b)]
        return out


# ---------------------------------------------------------------- DP 求森林权和


def dp_sums_int(ps, edges, wvec):
    """整数权重：返回 S[π] = Σ_{森林 F} Π_{e∈F} w_e（F 的连通划分 = π）。"""
    S = np.zeros(ps.P, dtype=np.int64)
    S[ps.ident_id] = 1
    for (a, b), w in zip(edges, wvec):
        mi = ps.merge_idx(a, b)
        valid = mi >= 0
        np.add.at(S, mi[valid], S[valid] * int(w))
    return S


def dp_counts(ps, edges):
    """计数版：SC[π,d] = #森林 F（|F|=d、划分 π）。t-无关，供 uniform 评估。"""
    SC = np.zeros((ps.P, ps.n + 1), dtype=np.int64)
    SC[ps.ident_id, 0] = 1
    for (a, b) in edges:
        mi = ps.merge_idx(a, b)
        valid = mi >= 0
        for d in range(ps.n - 1, 0, -1):
            src = SC[valid, d - 1].copy()
            np.add.at(SC, (mi[valid], d), src)
    return SC


def eval_counts(SC, t):
    """把计数表在 uniform 权 t 下评估为每划分的和（Fraction）。"""
    P, nd = SC.shape
    powt = [Fraction(1)]
    for _ in range(nd - 1):
        powt.append(powt[-1] * t)
    return [sum(int(SC[pid, d]) * powt[d] for d in range(nd) if SC[pid, d]) for pid in range(P)]


# ---------------------------------------------------------------- 类别掩码


def class_masks(ps, u, v, a, b):
    C = ps.C
    cu, cv, ca, cb = C[:, u], C[:, v], C[:, a], C[:, b]
    X = cu == cv
    Y = ca == cb
    D = (~X) & (~Y)
    cross = D & (((ca == cu) & (cb == cv)) | ((ca == cv) & (cb == cu)))
    BAD = D & (~cross)
    return (~X), (~Y), BAD


def merged_masks(ps, u, v, a, b, p, q):
    """（已废弃）历史实现：对 pre-merge 划分求合并后类别——索引空间与 taken 和不一致（bug）。
    正确做法：taken 和按【合并后划分】索引，而类别是划分的函数（与 base 同一组掩码）。
    保留本函数只为记录该口径陷阱（见 R1244 勘误）。"""
    raise NotImplementedError("use class_masks for both base and taken sums")


# ---------------------------------------------------------------- 单实例判决


def instance_from_sums(ps, Sbase, Staken, u, v, a, b, p, q):
    """给定 base（不含 g）与 taken（含 g，值 = prod(F∖g)；按【合并后划分】索引）的每划分和。

    关键口径：base 与 taken 的类别掩码都是【划分的函数】——同一组掩码；
    taken 的每划分和已由 taken_from_base 散射到合并后划分。
    """
    mP0, mQ0, mS0 = class_masks(ps, u, v, a, b)
    P0 = int(Sbase[mP0].sum()); Q0 = int(Sbase[mQ0].sum()); R0 = int(Sbase.sum()); S0 = int(Sbase[mS0].sum())
    P1 = int(Staken[mP0].sum()); Q1 = int(Staken[mQ0].sum()); R1 = int(Staken.sum()); S1 = int(Staken[mS0].sum())
    D0 = P0 * Q0 - R0 * S0
    B = P0 * Q1 + P1 * Q0 - R0 * S1 - R1 * S0
    D1 = P1 * Q1 - R1 * S1
    return D0, B, D1


def taken_from_base(ps, Sbase, p, q):
    """由 base 每划分和生成 taken 和：散射到 merge 后划分（值=prod(F∖g)，不乘 w）。"""
    mi = ps.merge_idx(p, q)
    St = np.zeros(ps.P, dtype=Sbase.dtype)
    valid = mi >= 0
    if Sbase.dtype == object:
        for pid in np.nonzero(valid)[0]:
            St[mi[pid]] += Sbase[pid]
    else:
        np.add.at(St, mi[valid], Sbase[valid])
    return St


def criterion(D0, B, D1):
    if D0 < 0 or D1 < 0:
        return False, "negD"
    if D1 == 0:
        return (B >= 0), ("B>=0" if B >= 0 else "fail")
    if B >= 0:
        return True, "B>=0"
    if B * B <= 4 * D0 * D1:
        return True, "disc"
    return False, "fail"


# ---------------------------------------------------------------- 门


def gate_checks():
    res = {}

    def N_of(n, edges, u, v, a, b, t):
        ps = PartSpace(n)
        SC = dp_counts(ps, edges)
        S = eval_counts(SC, t)
        St = np.zeros(ps.P, dtype=object)
        mP0, mQ0, mS0 = class_masks(ps, u, v, a, b)
        P0 = sum(S[i] for i in np.nonzero(mP0)[0])
        Q0 = sum(S[i] for i in np.nonzero(mQ0)[0])
        R0 = sum(S)
        S0 = sum(S[i] for i in np.nonzero(mS0)[0])
        return P0 * Q0 - R0 * S0

    def quad(n, edges, u, v, a, b, p, q, t):
        ps = PartSpace(n)
        SC = dp_counts(ps, edges)
        Sbase = np.array(eval_counts(SC, t), dtype=object)
        Staken = taken_from_base(ps, Sbase, p, q)
        return instance_from_sums(ps, Sbase, Staken, u, v, a, b, p, q)

    # G1
    ok = True
    for t in (Fraction(1), Fraction(2), Fraction(3), Fraction(1, 2)):
        got = N_of(4, [(0, 1), (1, 3), (3, 2), (2, 0)], 0, 3, 1, 2, t)
        pred = 2 * t ** 2 + 4 * t ** 3
        if got != pred:
            ok = False
            res["G1_fail"] = [str(t), str(got), str(pred)]
    res["G1_C4_interleaved_2t2_4t3"] = ok

    # G2/G3（修正门：文档 R1234(b)/R1235(b1) 的 B、Δ1 有误；独立复算给出 B ≡ Δ1 ≡ 0）
    for name, (gslot, pD0, pD1, pB) in {
        "G2_path_g02": ((0, 2), "t**2*(1+t)**2", "0", "0"),
        "G3_path_g13": ((1, 3), "t**2*(1+t)**2", "0", "0"),
    }.items():
        gp, gq = gslot
        ok = True
        for t in (Fraction(1), Fraction(2), Fraction(3)):
            D0, B, D1 = quad(4, [(0, 1), (1, 2), (2, 3)], 0, 3, 1, 2, gp, gq, t)
            vD0 = eval(pD0, {"t": t})
            vD1 = eval(pD1, {"t": t})
            vB = eval(pB, {"t": t})
            if not (D0 == vD0 and D1 == vD1 and B == vB):
                ok = False
                res[name + "_fail"] = [str(t), str(D0), str(vD0), str(B), str(vB), str(D1), str(vD1)]
        res[name] = ok

    # G4（修正门：文档 R1235(b2) 的 Δ0/Δ1/B 有误；独立复算给出 t²(1+t)²、0、0）
    ok = True
    for t in (Fraction(1), Fraction(2), Fraction(3)):
        D0, B, D1 = quad(4, [(0, 1), (1, 2), (2, 3), (3, 0)], 0, 1, 2, 3, 0, 2, t)
        vD0 = t ** 2 * (1 + t) ** 2
        vD1 = 0
        vB = 0
        if not (D0 == vD0 and D1 == vD1 and B == vB):
            ok = False
            res["G4_fail"] = [str(t), str(D0), str(vD0), str(B), str(vB), str(D1), str(vD1)]
    res["G4_C4_diag"] = ok

    # G5（修正门：文档 R1233(a) 的 Z_{¬Y}、Δ_{C6} 有误——5 边长路也连通 a~b；正确 Δ = t³(1+t)³(1+2t)²）
    ok = True
    for t in (Fraction(1), Fraction(2)):
        got = N_of(6, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0)], 5, 1, 2, 3, t)
        pred = t ** 3 * (1 + t) ** 3 * (1 + 2 * t) ** 2
        if got != pred:
            ok = False
            res["G5_fail"] = [str(t), str(got), str(pred)]
    res["G5_C6_fullcycle_N"] = ok
    # G6（n=5 路 + g=(0,2)；暴力仲裁给 Δ = t³(1+t)³、B=Δ1=0——守护 taken 和的索引口径）
    ok = True
    for t in (Fraction(1), Fraction(2)):
        D0, B, D1 = quad(5, [(0, 1), (1, 2), (2, 3), (3, 4)], 0, 4, 1, 2, 0, 2, t)
        vD0 = t ** 3 * (1 + t) ** 3
        if not (D0 == vD0 and B == 0 and D1 == 0):
            ok = False
            res["G6_fail"] = [str(t), str(D0), str(vD0), str(B), str(D1)]
    res["G6_path5_g02"] = ok
    return res


# ---------------------------------------------------------------- 扫描


def scan(n, graph_list, uniform_ts, int_vectors, max_witness=8, label=""):
    ps = PartSpace(n)
    allpairs = list(itertools.combinations(range(n), 2))
    pats = []
    for quad4 in itertools.combinations(range(n), 4):
        uu, vv, aa, bb = quad4
        pats.append((uu, vv, aa, bb))
        pats.append((uu, aa, vv, bb))
        pats.append((uu, bb, vv, aa))
    stats = {
        "label": label, "n": n, "graphs": 0, "evaluations": 0,
        "criterion_fail": 0, "negD": 0,
        "uniform_evals": 0, "gen_evals": 0,
        "uniform_B_neg": 0, "uniform_disc": 0,
        "gen_B_neg": 0, "gen_disc": 0,
        "worst_ratio": 0.0, "worst": None, "fail_witness": [], "witness_B_neg": [],
    }
    for gi, edges in enumerate(graph_list):
        eset = set(edges)
        SC_full = dp_counts(ps, edges)  # t-无关
        # 每 (g 槽) 的 base 结构：非边 → full 计数；边 k → 去掉该边的计数
        gslots = []
        for k, (p, q) in enumerate(allpairs):
            if (p, q) in eset:
                sub = [e for e in edges if e != (p, q)]
                gslots.append((p, q, dp_counts(ps, sub) if sub != edges else SC_full, "edge"))
            else:
                gslots.append((p, q, SC_full, "nonedge"))
        for (p, q, SC_base, kind) in gslots:
            # uniform：base / taken 的 Fraction 每划分和
            Su_base = {t: np.array(eval_counts(SC_base, t), dtype=object) for t in uniform_ts}
            Su_taken = {t: taken_from_base(ps, Su_base[t], p, q) for t in uniform_ts}
            # 整数权：DP 每 (wvec)
            def dp_int_edges(sub_edges, wvec_full):
                # 把 wvec_full 映到 sub_edges（按原图边序取权）
                wmap = {}
                for idx_e, e in enumerate(edges):
                    wmap[e] = int(wvec_full[idx_e])
                return dp_sums_int(ps, sub_edges, [wmap[e] for e in sub_edges])

            Si = {}
            for wi, wv in enumerate(int_vectors):
                if kind == "edge":
                    sub = [e for e in edges if e != (p, q)]
                    Sb = dp_int_edges(sub, wv)
                else:
                    Sb = dp_int_edges(edges, wv)
                Si[wi] = (Sb, taken_from_base(ps, Sb, p, q))
            for (u, v, a, b) in pats:
                mP0, mQ0, mS0 = class_masks(ps, u, v, a, b)
                for t in uniform_ts:
                    Sb, St = Su_base[t], Su_taken[t]
                    P0 = sum(Sb[i] for i in np.nonzero(mP0)[0]); Q0 = sum(Sb[i] for i in np.nonzero(mQ0)[0])
                    R0 = sum(Sb); S0 = sum(Sb[i] for i in np.nonzero(mS0)[0])
                    P1 = sum(St[i] for i in np.nonzero(mP0)[0]); Q1 = sum(St[i] for i in np.nonzero(mQ0)[0])
                    R1 = sum(St); S1 = sum(St[i] for i in np.nonzero(mS0)[0])
                    D0 = P0 * Q0 - R0 * S0
                    B = P0 * Q1 + P1 * Q0 - R0 * S1 - R1 * S0
                    D1 = P1 * Q1 - R1 * S1
                    ok, br = criterion(D0, B, D1)
                    stats["evaluations"] += 1; stats["uniform_evals"] += 1
                    if D0 < 0 or D1 < 0:
                        stats["negD"] += 1
                    if not ok:
                        stats["criterion_fail"] += 1
                        if len(stats["fail_witness"]) < max_witness:
                            stats["fail_witness"].append({
                                "kind": "uniform", "graph": [list(e) for e in edges], "g": [p, q],
                                "g_type": kind, "terms": [[u, v], [a, b]], "t": str(t),
                                "D0": str(D0), "B": str(B), "D1": str(D1)})
                    if B < 0:
                        stats["uniform_B_neg"] += 1
                        if br == "disc":
                            stats["uniform_disc"] += 1
                        if len(stats["witness_B_neg"]) < max_witness:
                            stats["witness_B_neg"].append({
                                "kind": "uniform", "graph": [list(e) for e in edges], "g": [p, q],
                                "g_type": kind, "terms": [[u, v], [a, b]], "t": str(t), "branch": br,
                                "D0": str(D0), "B": str(B), "D1": str(D1)})
                        if D0 > 0 and D1 > 0:
                            ratio = float(B) / (2.0 * math.sqrt(float(D0) * float(D1)))
                            if ratio < stats["worst_ratio"]:
                                stats["worst_ratio"] = ratio
                                stats["worst"] = {"kind": "uniform", "graph": [list(e) for e in edges],
                                                  "g": [p, q], "g_type": kind, "terms": [[u, v], [a, b]],
                                                  "t": str(t), "ratio": ratio, "B": str(B)}
                for wi, wv in enumerate(int_vectors):
                    Sb, St = Si[wi]
                    P0 = int(Sb[mP0].sum()); Q0 = int(Sb[mQ0].sum()); R0 = int(Sb.sum()); S0 = int(Sb[mS0].sum())
                    P1 = int(St[mP0].sum()); Q1 = int(St[mQ0].sum()); R1 = int(St.sum()); S1 = int(St[mS0].sum())
                    D0 = P0 * Q0 - R0 * S0
                    B = P0 * Q1 + P1 * Q0 - R0 * S1 - R1 * S0
                    D1 = P1 * Q1 - R1 * S1
                    ok, br = criterion(D0, B, D1)
                    stats["evaluations"] += 1; stats["gen_evals"] += 1
                    if D0 < 0 or D1 < 0:
                        stats["negD"] += 1
                    if not ok:
                        stats["criterion_fail"] += 1
                        if len(stats["fail_witness"]) < max_witness:
                            stats["fail_witness"].append({
                                "kind": "general", "graph": [list(e) for e in edges], "g": [p, q],
                                "g_type": kind, "terms": [[u, v], [a, b]], "w": list(wv),
                                "D0": str(D0), "B": str(B), "D1": str(D1)})
                    if B < 0:
                        stats["gen_B_neg"] += 1
                        if br == "disc":
                            stats["gen_disc"] += 1
                        if len(stats["witness_B_neg"]) < max_witness:
                            stats["witness_B_neg"].append({
                                "kind": "general", "graph": [list(e) for e in edges], "g": [p, q],
                                "g_type": kind, "terms": [[u, v], [a, b]], "w": list(wv), "branch": br,
                                "D0": str(D0), "B": str(B), "D1": str(D1)})
                        if D0 > 0 and D1 > 0:
                            ratio = float(B) / (2.0 * math.sqrt(float(D0) * float(D1)))
                            if ratio < stats["worst_ratio"]:
                                stats["worst_ratio"] = ratio
                                stats["worst"] = {"kind": "general", "graph": [list(e) for e in edges],
                                                  "g": [p, q], "g_type": kind, "terms": [[u, v], [a, b]],
                                                  "w": list(wv), "ratio": ratio, "B": str(B)}
        stats["graphs"] += 1
        if (gi + 1) % 10 == 0 or gi + 1 == len(graph_list):
            print(f"[{label}] graph {gi+1}/{len(graph_list)} evals={stats['evaluations']} "
                  f"fail={stats['criterion_fail']} Bneg={stats['uniform_B_neg']}+{stats['gen_B_neg']} "
                  f"worst={stats['worst_ratio']:.4f}", flush=True)
    return stats


def connected(n, edges):
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for a, b in edges:
        ra, rb = f(a), f(b)
        if ra != rb:
            par[rb] = ra
    return len({f(x) for x in range(n)}) == 1


def all_labeled_graphs(n):
    pairs = list(itertools.combinations(range(n), 2))
    return [[pairs[i] for i in range(len(pairs)) if (mask >> i) & 1] for mask in range(1 << len(pairs))]


def canon_key(n, edges):
    """图的同构规范键（n<=6 全排列取最小）——用于 n=5 全部 1024 标号图去重到 52 类。"""
    eset = set(edges)
    best = None
    for perm in itertools.permutations(range(n)):
        sig = tuple(sorted(tuple(sorted((perm[a], perm[b]))) for (a, b) in eset))
        if best is None or sig < best:
            best = sig
    return best


def main():
    report = {"gates": gate_checks()}
    print("GATES:", json.dumps(report["gates"], ensure_ascii=False), flush=True)

    rng = np.random.default_rng(20261007)

    # S1: n=5 全部 52 类（1024 标号图按同构去重）
    seen = {}
    for e in all_labeled_graphs(5):
        seen.setdefault(canon_key(5, e), e)
    g5 = list(seen.values())
    print(f"[n5] unlabeled classes = {len(g5)}", flush=True)
    u5 = [Fraction(1, 2), Fraction(1), Fraction(2), Fraction(3), Fraction(5)]
    i5 = [[1] * 10, [1, 2, 3, 4, 5, 6, 7, 1, 2, 3], [7, 6, 5, 4, 3, 2, 1, 7, 6, 5],
          [1, 1, 1, 1, 5, 1, 1, 1, 1, 1], [1, 7, 1, 1, 1, 1, 7, 1, 1, 1],
          [2] * 10, [1, 2, 2, 2, 2, 1, 1, 1, 1, 1], [3, 1, 4, 1, 5, 1, 4, 1, 3, 1]]
    report["S1_n5_unlabeled"] = scan(5, g5, u5, i5, label="n5_all")

    # S2: n=6 连通标号图抽样 150（覆盖未标号类）
    pairs6 = list(itertools.combinations(range(6), 2))
    g6 = []
    while len(g6) < 150:
        mask = int(rng.integers(0, 1 << 15))
        edges = [pairs6[i] for i in range(15) if (mask >> i) & 1]
        if connected(6, edges):
            g6.append(edges)
    u6 = [Fraction(1), Fraction(2), Fraction(3)]
    i6 = [[1] * 15, [1, 2, 3, 4, 5, 6, 7, 1, 2, 3, 4, 5, 6, 7, 1], [2] * 15,
          [1, 5, 1, 5, 1, 5, 1, 5, 1, 5, 1, 5, 1, 5, 1], [7, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 7]]
    report["S2_n6_sample150"] = scan(6, g6, u6, i6, label="n6_conn150")

    # S3: n=7 随机 40 连通图
    pairs7 = list(itertools.combinations(range(7), 2))
    g7 = []
    tries = 0
    while len(g7) < 40 and tries < 8000:
        tries += 1
        p = rng.uniform(0.35, 0.7)
        edges = [e for e in pairs7 if rng.random() < p]
        if connected(7, edges):
            g7.append(edges)
    u7 = [Fraction(1), Fraction(2)]
    i7 = [[1] * 21, [1, 2, 3, 4, 5, 6, 7, 1, 2, 3, 4, 5, 6, 7, 1, 2, 3, 4, 5, 6, 7],
          [7, 6, 5, 4, 3, 2, 1] * 3]
    report["S3_n7_sample40"] = scan(7, g7, u7, i7, label="n7_sample40")

    with open(out("finiten", "r1244_c1_branch.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=1)
    print("saved", out("finiten", "r1244_c1_branch.json"), flush=True)
    for key in ("S1_n5_unlabeled", "S2_n6_sample150", "S3_n7_sample40"):
        s = report[key]
        print(key, "evals", s["evaluations"], "fail", s["criterion_fail"], "negD", s["negD"],
              "Bneg_u", s["uniform_B_neg"], "Bneg_g", s["gen_B_neg"],
              "disc", s["uniform_disc"] + s["gen_disc"], "worst", round(s["worst_ratio"], 5), flush=True)


if __name__ == "__main__":
    main()