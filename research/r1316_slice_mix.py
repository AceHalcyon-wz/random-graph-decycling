#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
R1316 —— GAP-50「混合引理」的精确判决实验（随机图去环数 P1a / Kahn 猜想）

背景（项目上下文）
----------------
* 事实 A（Feder–Mihail 1992 + R1241）：balanced 拟阵的每个截断 T^k(M) 仍 balanced
  ==> 固定大小 k 的独立集均匀测度 mu_k 两两负相关（NC）。图拟阵正则 ==> balanced
  ==> 每个「边数切片」测度 mu_k（均匀于恰有 k 条边的森林）都有 NC。
* 待证（GAP-50）：fugacity 混合测度 mu = sum_k lambda_k mu_k（lambda_k ∝ f_k t^k）是否也有 NC。

混合公式（D-94(a) 同族）：
    Cov_mu(1_e,1_f) = sum_k lambda_k Cov_k(1_e,1_f)
                      + sum_{k<j} lambda_k lambda_j (m^e_k - m^e_j)(m^f_k - m^f_j)
其中 m^e_k = P(e in F | |F|=k) = f_{k-1}(M/e)/f_k(M)。

本脚本做的事
------------
1. 切片单调性：m^e_k 是否对 k 单调不减（精确整数交叉相乘判决），
   并核验其「强形式」 f_{k-1}(M/e) f_{k+1}(M) <= f_k(M/e) f_k(M)（实为等价写法，见报告）。
2. 混合项 vs 切片项：精确算出 slice 项（<=0）与 mixing 项（>=0）及比值 |M|/|S|。
3. Kahn 反例猎杀：max over (图, 边对, fugacity t) 的 Cov_mu，判定是否出现 > 0。
   含对抗性搜索（D-132）：系数级门（多项式系数全非正 ==> 对一切 t>0 安全）、
   浮点定位 + 精确有理复核、宽 t 网格、以及非均匀权重幂型射线扫描。
4. Var(|F|) <= E|F|（= R1214 的 d=1 方向投影）的判决。

算术纪律（D-121 / D-126 / D-132）
--------------------------------
* 全部计数为**精确整数**（numpy int64，越界自动转 object/bigint）。
* 一切符号判决用 Python int / Fraction；浮点仅用于**定位候选 t**，判决一律精确复核。

核心算法
--------
森林多项式 f_k 用「集合划分 DP」（状态 = 已选边导出的连通划分，值 = 按边数分桶的多项式）：
    处理边 i=(u,v)：不选 -> 状态不变；选 -> 若 u,v 在同块则成环（禁止），否则合并两块并 x 移位。
状态数 <= Bell(n)。收缩用 union-find 式重标号；环边（matroid loop）按「不在任何独立集中」删除。
联合计数用收缩：# {|F|=k, e,f in F} = f_{k-2}(M/e/f)。

用法
----
    python research/r1316_slice_mix.py            # 全量（后台运行，约 10-20 分钟）
    python research/r1316_slice_mix.py --quick    # 快速自检（锚点 + 小样本）
    python research/r1316_slice_mix.py --stage mono|pairs|var|weighted
"""

from __future__ import annotations

import argparse
import heapq
import itertools
import json
import os
import random
import sys
import time
from fractions import Fraction

import numpy as np

try:
    import networkx as nx
except Exception:  # pragma: no cover
    nx = None

OUT_JSON = r"D:\Users\15272\Desktop\AI4MATH\decycling_results\finiten\r1316_slice_mix.json"
INT64_SAFE = 1 << 62

# --------------------------------------------------------------------------------------
# 1. 划分 / 森林多项式 DP
# --------------------------------------------------------------------------------------

_PCTX_CACHE: dict[int, "PCtx"] = {}


def _canon_rows(L: np.ndarray) -> np.ndarray:
    """把 (S,n) 的标号矩阵按「首次出现序」规范化：canon[j] = L[j] 所在块的首现序号。"""
    S, n = L.shape
    is_first = np.ones((S, n), dtype=bool)
    for j in range(n):
        for i in range(j):
            is_first[:, j] &= (L[:, j] != L[:, i])
    cum = np.cumsum(is_first, axis=1)          # cum[j] = L[:j+1] 中互异值的个数
    fp = np.tile(np.arange(n, dtype=np.int64)[None, :], (S, 1))
    for j in range(n):                          # fp[j] = L[j] 首次出现的下标
        for i in range(j - 1, -1, -1):
            fp[:, j] = np.where(L[:, i] == L[:, j], i, fp[:, j])
    return np.take_along_axis(cum, fp, axis=1) - 1


class PCtx:
    """n 个顶点的全部集合划分（restricted growth string 编码）+ 合并转移表。"""

    def __init__(self, n: int):
        self.n = n
        parts: list[tuple] = []
        cur: list[int] = []

        def rec(i: int, nb: int) -> None:
            if i == n:
                parts.append(tuple(cur))
                return
            for b in range(nb + 1):
                cur.append(b)
                rec(i + 1, nb if b < nb else b + 1)
                cur.pop()

        rec(0, 0)
        self.parts = np.array(parts, dtype=np.int64)          # (S, n)
        self.S = len(parts)
        pw = np.int64(n) ** np.arange(n, dtype=np.int64)
        self.codes = self.parts @ pw
        order = np.argsort(self.codes)
        self.sorted_codes = self.codes[order]
        self.order_idx = order
        # 全单点划分 (0,1,2,...,n-1)
        init_code = sum(j * int(n) ** j for j in range(n))
        self.init = int(self.order_idx[int(np.searchsorted(self.sorted_codes, init_code))])
        self.merge: dict[tuple[int, int], np.ndarray] = {}
        for u in range(n):
            for v in range(u + 1, n):
                self.merge[(u, v)] = self._merge_arr(u, v)

    def _merge_arr(self, u: int, v: int) -> np.ndarray:
        P = self.parts
        same = P[:, u] == P[:, v]
        bu = P[:, u][:, None]
        bv = P[:, v][:, None]
        newL = np.where(P == bv, bu, P)
        canon = _canon_rows(newL)
        pw = np.int64(self.n) ** np.arange(self.n, dtype=np.int64)
        codes = canon @ pw
        pos = np.searchsorted(self.sorted_codes, codes)
        tgt = self.order_idx[pos]
        return np.where(same, -1, tgt)


def get_ctx(n: int) -> PCtx:
    c = _PCTX_CACHE.get(n)
    if c is None:
        c = PCtx(n)
        _PCTX_CACHE[n] = c
    return c


def forest_poly(n: int, edges, shifts=None, dtype=np.int64,
                offset: int | None = None, length: int | None = None) -> np.ndarray:
    """森林生成多项式（精确整数系数）。

    shifts[g] = 边 g 的指数（默认全 1 ==> 按边数分桶，返回 f_k = 恰 k 条边的森林数）。
    返回数组 P，长度 L = 1 + sum|shifts|，偏移 S = sum max(0,-shifts[g])：
        P[i] = #{森林 F : sum_{g in F} shifts[g] = i - S}
    自环（matroid loop）不出现在任何独立集中，等价删除（与 shifts 同步剔除）。

    注意（加权扫描的正确性关键）：删环会改变内部偏移 S。多个多项式要做逐项卷积/相减时，
    必须用**同一 offset/length**（调用方传 offset=sum_g max(0,-a_g)、length=1+sum_g|a_g|），
    否则各项指数错位，Δ 的符号判决会完全失效。
    """
    if shifts is None:
        shifts = [1] * len(list(edges))
    else:
        shifts = list(shifts)
    # 环边剔除必须与 shifts 同步（否则加权指数错位）
    keep = [(int(u), int(v), int(s)) for (u, v), s in zip(edges, shifts) if int(u) != int(v)]
    E = [(u, v) for (u, v, _s) in keep]
    shifts = [s for (_u, _v, s) in keep]
    m = len(E)
    S = sum(-s for s in shifts if s < 0)
    L = 1 + sum(abs(s) for s in shifts)
    if offset is not None:
        S = int(offset)
    if length is not None:
        L = int(length)
    if m == 0:
        out = np.zeros(L, dtype=dtype)
        out[S] = 1
        return out
    if n <= 0:
        out = np.zeros(L, dtype=dtype)
        out[S] = 1
        return out
    ctx = get_ctx(n)
    A = np.zeros((ctx.S, L), dtype=dtype)
    A[ctx.init, S] = 1
    active = np.array([ctx.init], dtype=np.int64)
    for (u, v), s in zip(E, shifts):
        if u > v:
            u, v = v, u
        tgt = ctx.merge[(u, v)]
        B = np.zeros_like(A)
        B[active] = A[active]
        t = tgt[active]
        sel = t >= 0
        if sel.any():
            ai = active[sel]
            tv = t[sel]
            sh = np.zeros((len(ai), L), dtype=dtype)
            if s >= 0:
                if s < L:
                    sh[:, s:] = A[ai, : L - s]
            else:
                if -s < L:
                    sh[:, : L + s] = A[ai, -s:]
            np.add.at(B, tv, sh)
            active = np.unique(np.concatenate([active, tv]))
        A = B
    res = A.sum(axis=0)
    if dtype is np.int64 and int(np.max(np.abs(res))) > INT64_SAFE:
        return forest_poly(n, edges, shifts, dtype=object)
    return res


def forest_f(n: int, edges) -> list[int]:
    """f[k] = 恰 k 条边的森林数（k = 0..m）。"""
    return [int(x) for x in forest_poly(n, edges)]


# --------------------------------------------------------------------------------------
# 2. 收缩
# --------------------------------------------------------------------------------------

def contract_seq(n: int, edges, idxs):
    """依次收缩给定下标的边（matroid 收缩）。

    返回 (n', edges')；若某一步待收缩的边已是环（==> 不存在同时含这些边的森林）返回 None。
    结果中可能含环（调用方按 matroid loop 删除即可）；孤立顶点被剔除以缩小状态空间。
    """
    lab = list(range(n))
    cur = {i: (int(edges[i][0]), int(edges[i][1])) for i in range(len(edges))}
    for idx in idxs:
        u, v = cur[idx]
        cu, cv = lab[u], lab[v]
        if cu == cv:
            return None
        for i in range(n):
            if lab[i] == cv:
                lab[i] = cu
        del cur[idx]
    used = set()
    for (u, v) in cur.values():
        used.add(lab[u])
        used.add(lab[v])
    vals = sorted(set(lab))
    mp = {x: i for i, x in enumerate(vals)}
    # 注意：保留环边（按原顺序），使返回边数与「剩余原边」一一对应（加权 shifts 才不会错位）；
    # 环边是 matroid loop，forest_poly 内部会按「不在任何独立集中」剔除。
    newE = [(mp[lab[u]], mp[lab[v]]) for (u, v) in cur.values()]
    # 去掉孤立顶点后的重标号
    keep = sorted({mp[x] for x in used})
    remap = {old: i for i, old in enumerate(keep)}
    newE2 = [(remap[a], remap[b]) for (a, b) in newE]
    return (len(keep), newE2)


# --------------------------------------------------------------------------------------
# 3. 暴力校验（D-101：与独立实现交叉核对）
# --------------------------------------------------------------------------------------

def brute_forest_f(n: int, edges) -> list[int]:
    m = len(edges)
    f = [0] * (m + 1)
    for mask in range(1 << m):
        parent = list(range(n))

        def find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        ok = True
        for g in range(m):
            if not (mask >> g) & 1:
                continue
            u, v = edges[g]
            ru, rv = find(u), find(v)
            if ru == rv:
                ok = False
                break
            parent[ru] = rv
        if ok:
            f[bin(mask).count("1")] += 1
    return f


# --------------------------------------------------------------------------------------
# 4. 精确求值 / 卷积
# --------------------------------------------------------------------------------------

def _pow_list(base: int, D: int) -> list[int]:
    out = [1] * (D + 1)
    for k in range(1, D + 1):
        out[k] = out[k - 1] * base
    return out


def eval_int(coeffs, p: int, q: int, D: int, pw_p=None, pw_q=None) -> int:
    """Sigma_k coeffs[k] p^k q^{D-k}（精确整数） = value(t=p/q) * q^D。"""
    if pw_p is None:
        pw_p = _pow_list(p, D)
    if pw_q is None:
        pw_q = _pow_list(q, D)
    v = 0
    for k in range(D + 1):
        c = int(coeffs[k]) if k < len(coeffs) else 0
        if c:
            v += c * pw_p[k] * pw_q[D - k]
    return v


def safe_conv(a, b) -> np.ndarray:
    aa = np.asarray(a)
    bb = np.asarray(b)
    mx = int(np.max(np.abs(aa))) * int(np.max(np.abs(bb)))
    bound = mx * int(min(len(aa), len(bb)))
    if bound < INT64_SAFE:
        return np.convolve(aa.astype(np.int64), bb.astype(np.int64))
    return np.convolve(aa.astype(object), bb.astype(object))


def poly_eval_float(coeffs, t: float) -> float:
    v = 0.0
    for c in reversed(list(coeffs)):
        v = v * t + float(c)
    return v


# --------------------------------------------------------------------------------------
# 5. 图与 fugacity 网格
# --------------------------------------------------------------------------------------

TVALS = [Fraction(1, 1000), Fraction(1, 100), Fraction(1, 30), Fraction(1, 10),
         Fraction(1, 3), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(3),
         Fraction(5), Fraction(10), Fraction(30), Fraction(100), Fraction(1000)]

TGRID_FLOAT = np.logspace(-4, 4, 81)


def graph_from_edges(n: int, edges):
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from([(int(u), int(v)) for (u, v) in edges])
    return G


def norm_edges(edges):
    return sorted({(min(int(u), int(v)), max(int(u), int(v))) for (u, v) in edges})


def edges_of(G):
    return norm_edges([(int(u), int(v)) for (u, v) in G.edges()])


# --------------------------------------------------------------------------------------
# 6. 单图分析
# --------------------------------------------------------------------------------------

class GraphAnalysis:
    __slots__ = ("n", "m", "edges", "f", "r", "cs", "Ns", "pairs", "bridges", "block_of")

    def __init__(self, n, edges):
        self.n = n
        self.edges = norm_edges(edges)
        self.m = len(self.edges)
        self.f = forest_f(n, self.edges)
        nz = [k for k, v in enumerate(self.f) if v > 0]
        self.r = max(nz) if nz else 0
        self.f = self.f[: self.r + 1]
        self.cs: list[list[int]] = []
        self.Ns: dict[tuple[int, int], list[int]] = {}
        self.pairs: list[tuple[int, int]] = []
        G = graph_from_edges(n, self.edges)
        try:
            self.bridges = {tuple(sorted((int(a), int(b)))) for (a, b) in nx.bridges(G)}
        except Exception:
            self.bridges = set()
        # 块分解（割点胶合 ==> 测度按块因子化 ==> 跨块边对 Cov == 0，恒等退化）
        self.block_of: dict[tuple[int, int], int] = {}
        try:
            comps = [set(c) for c in nx.biconnected_components(G)]
            for ei, (u, v) in enumerate(self.edges):
                for bid, comp in enumerate(comps):
                    if u in comp and v in comp:
                        self.block_of[(u, v)] = bid
                        break
        except Exception:
            self.block_of = {}
        for ei, e in enumerate(self.edges):
            if e not in self.block_of:
                self.block_of[e] = 1000 + ei     # 桥/未归属：各自独立，必被剔除

    # ---- 单边：c^e_k = # 恰 k 条边且含 e 的森林 = f_{k-1}(M/e) ----
    def build_single(self):
        for ei in range(self.m):
            ce = contract_seq(self.n, self.edges, [ei])
            if ce is None:
                self.cs.append([0] * (self.r + 1))
                continue
            h = forest_f(ce[0], ce[1])
            vec = [0] * (self.r + 1)
            for k in range(1, self.r + 1):
                if k - 1 < len(h):
                    vec[k] = h[k - 1]
            self.cs.append(vec)

    # ---- 成对：N_ef,k = # 恰 k 条边且含 e,f 的森林 = f_{k-2}(M/e/f) ----
    def build_pairs(self):
        for i, j in itertools.combinations(range(self.m), 2):
            self.pairs.append((i, j))
            cf = contract_seq(self.n, self.edges, [i, j])
            vec = [0] * (self.r + 1)
            if cf is not None:
                g = forest_f(cf[0], cf[1])
                for k in range(2, self.r + 1):
                    if k - 2 < len(g):
                        vec[k] = g[k - 2]
            self.Ns[(i, j)] = vec


# --------------------------------------------------------------------------------------
# 7. 各 stage
# --------------------------------------------------------------------------------------

def stage_anchors() -> dict:
    """判别性锚点：C_n 上 m^e_k = k/n；K_4 上 (1/6, 1/3, 1/2)。"""
    out = {"cycles": [], "K4": None, "brute_cross": []}
    for n in range(3, 8):
        E = [(i, (i + 1) % n) for i in range(n)]
        ga = GraphAnalysis(n, E)
        ga.build_single()
        seq = [Fraction(ga.cs[0][k], ga.f[k]) for k in range(1, ga.r + 1)]
        expect = [Fraction(k, n) for k in range(1, ga.r + 1)]
        out["cycles"].append({
            "n": n, "rank": ga.r, "m_e": [str(s) for s in seq],
            "expected": [str(s) for s in expect],
            "match": all(a == b for a, b in zip(seq, expect)),
            "monotone": all(seq[i] <= seq[i + 1] for i in range(len(seq) - 1)),
        })
    K4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    ga = GraphAnalysis(4, K4)
    ga.build_single()
    seq = [Fraction(ga.cs[0][k], ga.f[k]) for k in range(1, ga.r + 1)]
    out["K4"] = {
        "f": [int(x) for x in ga.f], "rank": ga.r,
        "m_e": [str(s) for s in seq],
        "expected": ["1/6", "1/3", "1/2"],
        "match": [str(s) for s in seq] == ["1/6", "1/3", "1/2"],
        "monotone": all(seq[i] <= seq[i + 1] for i in range(len(seq) - 1)),
    }
    # 与暴力枚举交叉核对（D-101）
    rng = random.Random(20261010)
    for trial in range(40):
        n = rng.randint(2, 6)
        dens = rng.choice([0.3, 0.5, 0.8])
        G = nx.gnp_random_graph(n, dens, seed=rng.randint(0, 10 ** 6))
        E = edges_of(G)
        if len(E) > 16:
            continue
        a = forest_f(n, E)
        b = brute_forest_f(n, E)
        out["brute_cross"].append({"n": n, "edges": [list(e) for e in E],
                                   "match": a[: len(b)] == b})
    out["brute_all_match"] = all(x["match"] for x in out["brute_cross"])
    out["cycles_all_match"] = all(x["match"] for x in out["cycles"])
    out["cycles_all_monotone"] = all(x["monotone"] for x in out["cycles"])
    return out


def monotonicity_scan(graphs, label: str) -> dict:
    """m^e_k 单调性 + 其等价的交叉相乘不等式。"""
    viol = []
    n_graphs = 0
    n_edges = 0
    n_checks = 0
    min_margin = None   # 最小的 (c_{k+1} f_k - c_k f_{k+1}) / (f_k f_{k+1}) 余量（>0 表示安全）
    worst = None
    t0 = time.time()
    for (n, E) in graphs:
        if not E:
            continue
        ga = GraphAnalysis(n, E)
        ga.build_single()
        n_graphs += 1
        for ei in range(ga.m):
            n_edges += 1
            c = ga.cs[ei]
            for k in range(1, ga.r):
                n_checks += 1
                lhs = c[k] * ga.f[k + 1]      # 应 <= rhs
                rhs = c[k + 1] * ga.f[k]
                if lhs > rhs:
                    viol.append({"n": n, "edges": [list(e) for e in ga.edges],
                                 "edge_index": ei, "edge": list(ga.edges[ei]),
                                 "k": k, "lhs": int(lhs), "rhs": int(rhs)})
                else:
                    gap = Fraction(rhs - lhs, ga.f[k] * ga.f[k + 1])
                    if min_margin is None or gap < min_margin:
                        min_margin = gap
                        worst = {"n": n, "edges": [list(e) for e in ga.edges],
                                 "edge_index": ei, "k": k, "gap": str(gap),
                                 "gap_float": float(gap)}
    return {
        "label": label,
        "n_graphs": n_graphs, "n_edges": n_edges, "n_checks": n_checks,
        "n_violations": len(viol),
        "violations_sample": viol[:20],
        "min_margin_gap": str(min_margin) if min_margin is not None else None,
        "min_margin_gap_float": float(min_margin) if min_margin is not None else None,
        "tightest_case": worst,
        "seconds": round(time.time() - t0, 2),
    }


def _pair_psi(ga: GraphAnalysis, i: int, j: int) -> np.ndarray:
    """Psi(t) = Z(t) N_ef(t) - c^e(t) c^f(t)；Cov_mu = Psi/Z^2。"""
    N = np.array(ga.Ns[(i, j)], dtype=np.int64)
    A = safe_conv(np.array(ga.f, dtype=np.int64), N)
    B = safe_conv(np.array(ga.cs[i], dtype=np.int64), np.array(ga.cs[j], dtype=np.int64))
    L = max(len(A), len(B))
    A2 = np.zeros(L, dtype=A.dtype)
    B2 = np.zeros(L, dtype=B.dtype)
    A2[: len(A)] = A
    B2[: len(B)] = B
    return A2 - B2


def pair_scan(graphs, label: str, do_decomp: bool,
              decomp_tvals=(Fraction(1, 10), Fraction(1), Fraction(10)),
              topk: int = 25) -> dict:
    """Kahn 反例猎杀 + 混合项/切片项分解。"""
    t0 = time.time()
    n_graphs = 0
    n_pairs = 0
    n_coeff_safe = 0
    n_slice_pos = 0
    cov_pos = []
    heap = []          # (-cov_float, ...) 绝对值最大（最不正）不关心；我们要最大 Cov
    heap_rel = []      # (-rho, ...) 相对余量
    max_cov = None          # 全局最大 Cov（>0 即 Kahn 反例）
    max_rho = None          # 全局最大 rho = Cov/(p_e p_f)
    max_cov_neg = None      # 严格负 Cov 中最大者（最接近 0 的真"余量"）
    max_rho_neg = None
    max_slice_cov = None
    n_tree_pairs_zero = 0
    n_cov_zero = 0
    n_skipped_degenerate = 0
    by_t: dict[str, dict] = {}
    decomp_by_t: dict[str, dict] = {}

    def _trow(t):
        key = str(t)
        row = by_t.get(key)
        if row is None:
            row = {"max_cov": None, "max_cov_float": None, "max_rho": None,
                   "max_rho_float": None, "n_pos": 0,
                   "max_cov_neg": None, "max_cov_neg_float": None,
                   "max_rho_neg": None, "max_rho_neg_float": None}
            by_t[key] = row
        return row
    decomp_stats = {"ratio_abs_max": None, "ratio_abs_sum": 0.0, "ratio_cnt": 0,
                    "mix_positive": 0, "mix_nonpositive": 0,
                    "ratio_ge_one": 0, "worst": None,
                    "ratio_neg_max": None, "worst_neg": None}
    for (n, E) in graphs:
        if len(E) < 2:
            continue
        ga = GraphAnalysis(n, E)
        if ga.r < 2:
            continue
        # 桥中性（R1220(c)）：Cov(beta, e) = 0 对一切 e，故含桥的边对恒等为 0，剔除以聚焦 2-边连通核
        brs = ga.bridges
        ga.build_single()
        ga.build_pairs()
        tot_pairs = len(ga.pairs)

        def _keep(ij):
            i, j = ij
            ei, ej = tuple(ga.edges[i]), tuple(ga.edges[j])
            if ei in brs or ej in brs:
                return False
            return ga.block_of.get(ei, -1) == ga.block_of.get(ej, -2)

        ga.pairs = [ij for ij in ga.pairs if _keep(ij)]
        n_skipped_degenerate += tot_pairs - len(ga.pairs)
        n_graphs += 1
        R = ga.r
        D = 2 * R
        f_arr = np.array(ga.f + [0] * (D + 1 - len(ga.f)), dtype=np.int64)
        # 浮点网格（仅用于定位候选 t）
        tg = TGRID_FLOAT
        P = len(tg)
        pw = np.ones((P, D + 1))
        for k in range(1, D + 1):
            pw[:, k] = pw[:, k - 1] * tg
        Zf = f_arr.astype(float) @ pw.T                    # (P,)
        Zf2 = Zf * Zf
        psi_list = []
        idx_list = []
        for (i, j) in ga.pairs:
            n_pairs += 1
            psi = _pair_psi(ga, i, j)
            psi_list.append(psi)
            idx_list.append((i, j))
        Pmat = np.zeros((len(psi_list), D + 1), dtype=float)
        for a, psi in enumerate(psi_list):
            Pmat[a, : len(psi)] = [float(x) for x in psi]
        covf = Pmat @ pw.T / Zf2[None, :]                  # (pairs, P)
        # 系数级门：Psi 系数全非正 ==> 对一切 t>0 有 Cov<=0
        coeff_ok = np.all(Pmat <= 0, axis=1)
        n_coeff_safe += int(coeff_ok.sum())
        # 切片协方差（精确，整数判决）：Cov_k = (N_k f_k - c^e_k c^f_k)/f_k^2
        for a, (i, j) in enumerate(idx_list):
            N = ga.Ns[(i, j)]
            ci, cj = ga.cs[i], ga.cs[j]
            for k in range(1, R + 1):
                num = N[k] * ga.f[k] - ci[k] * cj[k]
                if num > 0:
                    n_slice_pos += 1
                    max_slice_cov = _upd_max(max_slice_cov,
                                             (Fraction(num, ga.f[k] ** 2), n, ga.edges, i, j, k))
        # 逐对：浮点定位 + 精确复核（网格 + argmax）
        for a, (i, j) in enumerate(idx_list):
            psi = psi_list[a]
            cand_t = set()
            if not coeff_ok[a]:
                b = int(np.argmax(covf[a]))
                cand_t.add(_rat(tg[b]))
                if b > 0:
                    cand_t.add(_rat(tg[b - 1]))
                if b + 1 < P:
                    cand_t.add(_rat(tg[b + 1]))
            cand_t.update(TVALS)
            ci_ps = np.array(ga.cs[i] + [0] * (D + 1 - len(ga.cs[i])), dtype=np.int64)
            cj_ps = np.array(ga.cs[j] + [0] * (D + 1 - len(ga.cs[j])), dtype=np.int64)
            Nps = np.array(ga.Ns[(i, j)] + [0] * (D + 1 - len(ga.Ns[(i, j)])), dtype=np.int64)
            for t in cand_t:
                p, q = t.numerator, t.denominator
                pw_p = _pow_list(p, D)
                pw_q = _pow_list(q, D)
                Zh = eval_int(ga.f, p, q, D, pw_p, pw_q)
                Nh = eval_int(Nps, p, q, D, pw_p, pw_q)
                ch_i = eval_int(ci_ps, p, q, D, pw_p, pw_q)
                ch_j = eval_int(cj_ps, p, q, D, pw_p, pw_q)
                num = Zh * Nh - ch_i * ch_j
                if num > 0:
                    cov_pos.append({"n": n, "edges": [list(e) for e in ga.edges],
                                    "pair": [i, j], "t": str(t),
                                    "cov": str(Fraction(num, Zh * Zh)),
                                    "cov_float": float(Fraction(num, Zh * Zh))})
                cov = Fraction(num, Zh * Zh)
                rho = cov * Zh * Zh / (ch_i * ch_j) if ch_i and ch_j else None
                if cov == 0:
                    n_cov_zero += 1
                    if ga.m == ga.r:      # G 本身是森林 ==> 乘积测度 ==> Cov == 0 恒等
                        n_tree_pairs_zero += 1
                if max_cov is None or cov > max_cov[0]:
                    max_cov = (cov, n, ga.edges, i, j, t)
                if rho is not None and (max_rho is None or rho > max_rho[0]):
                    max_rho = (rho, n, ga.edges, i, j, t, float(rho))
                if cov < 0:
                    if max_cov_neg is None or cov > max_cov_neg[0]:
                        max_cov_neg = (cov, n, ga.edges, i, j, t)
                    if rho is not None and (max_rho_neg is None or rho > max_rho_neg[0]):
                        max_rho_neg = (rho, n, ga.edges, i, j, t, float(rho))
                # 逐 t 剖面
                row = _trow(t)
                if num > 0:
                    row["n_pos"] += 1
                if row["max_cov"] is None or cov > row["max_cov"]:
                    row["max_cov"] = cov
                    row["max_cov_float"] = float(cov)
                if rho is not None and (row["max_rho"] is None or rho > row["max_rho"]):
                    row["max_rho"] = rho
                    row["max_rho_float"] = float(rho)
                if cov < 0:
                    if row["max_cov_neg"] is None or cov > row["max_cov_neg"]:
                        row["max_cov_neg"] = cov
                        row["max_cov_neg_float"] = float(cov)
                    if rho is not None and (row["max_rho_neg"] is None or rho > row["max_rho_neg"]):
                        row["max_rho_neg"] = rho
                        row["max_rho_neg_float"] = float(rho)
                # top-k（按相对余量 rho，只收 Cov<0 的非退化者；越大越接近 0 越"危险"）
                if cov < 0 and rho is not None:
                    key = float(rho)
                    _push(heap_rel, key, topk, {
                        "n": n, "m": ga.m, "is_tree": bool(ga.m == ga.r),
                        "edges": [list(e) for e in ga.edges],
                        "pair": [i, j], "t": str(t), "cov": str(cov), "cov_float": float(cov),
                        "rho": str(rho), "rho_float": key})
        # ---- 分解（slice vs mixing）----
        if do_decomp:
            for t in decomp_tvals:
                p, q = t.numerator, t.denominator
                pw_p = _pow_list(p, R)
                pw_q = _pow_list(q, R)
                Zh = eval_int(ga.f, p, q, R, pw_p, pw_q)
                if Zh == 0:
                    continue
                for (i, j) in idx_list:
                    N = ga.Ns[(i, j)]
                    ci, cj = ga.cs[i], ga.cs[j]
                    ch_i = eval_int(ci, p, q, R, pw_p, pw_q)
                    ch_j = eval_int(cj, p, q, R, pw_p, pw_q)
                    Nh = eval_int(N, p, q, R, pw_p, pw_q)
                    cov = Fraction(Zh * Nh - ch_i * ch_j, Zh * Zh)
                    # slice 项 = sum_k lambda_k Cov_k（k=1 切片亦有 Cov_1 = -1/f_1^2，不可漏）
                    slice_term = Fraction(0)
                    for k in range(0, R + 1):
                        lam = Fraction(ga.f[k] * p ** k * q ** (R - k), Zh)
                        ck = Fraction(N[k] * ga.f[k] - ci[k] * cj[k], ga.f[k] ** 2)
                        slice_term += lam * ck
                    mix = cov - slice_term
                    dkey = str(t)
                    drow = decomp_by_t.get(dkey)
                    if drow is None:
                        drow = {"ratio_max": None, "ratio_max_cov_neg": None,
                                "ratio_sum": 0.0, "cnt": 0, "mix_pos": 0, "mix_nonpos": 0,
                                "worst": None, "worst_cov_neg": None}
                        decomp_by_t[dkey] = drow
                    if mix > 0:
                        decomp_stats["mix_positive"] += 1
                        drow["mix_pos"] += 1
                    else:
                        decomp_stats["mix_nonpositive"] += 1
                        drow["mix_nonpos"] += 1
                    if slice_term != 0:
                        dratio = abs(float(mix)) / abs(float(slice_term))
                        drow["ratio_sum"] += dratio
                        drow["cnt"] += 1
                        if drow["ratio_max"] is None or dratio > drow["ratio_max"]:
                            drow["ratio_max"] = dratio
                            drow["worst"] = {"n": n, "m": ga.m, "is_tree": bool(ga.m == ga.r),
                                             "edges": [list(e) for e in ga.edges],
                                             "pair": [i, j], "cov": str(cov),
                                             "slice": str(slice_term), "mix": str(mix),
                                             "ratio": dratio}
                        if cov < 0 and (drow["ratio_max_cov_neg"] is None
                                        or dratio > drow["ratio_max_cov_neg"]):
                            drow["ratio_max_cov_neg"] = dratio
                            drow["worst_cov_neg"] = {"n": n, "m": ga.m,
                                                     "is_tree": bool(ga.m == ga.r),
                                                     "edges": [list(e) for e in ga.edges],
                                                     "pair": [i, j], "cov": str(cov),
                                                     "slice": str(slice_term),
                                                     "mix": str(mix), "ratio": dratio}
                        ratio = dratio
                        decomp_stats["ratio_abs_sum"] += ratio
                        decomp_stats["ratio_cnt"] += 1
                        if ratio >= 1.0:
                            decomp_stats["ratio_ge_one"] += 1
                        if decomp_stats["ratio_abs_max"] is None or ratio > decomp_stats["ratio_abs_max"]:
                            decomp_stats["ratio_abs_max"] = ratio
                            decomp_stats["worst"] = {
                                "n": n, "is_tree": bool(ga.m == ga.r),
                                "edges": [list(e) for e in ga.edges], "pair": [i, j],
                                "t": str(t), "cov": str(cov), "slice": str(slice_term),
                                "mix": str(mix), "ratio": ratio}
                        if cov < 0 and (decomp_stats["ratio_neg_max"] is None
                                        or ratio > decomp_stats["ratio_neg_max"]):
                            decomp_stats["ratio_neg_max"] = ratio
                            decomp_stats["worst_neg"] = {
                                "n": n, "m": ga.m, "is_tree": bool(ga.m == ga.r),
                                "edges": [list(e) for e in ga.edges], "pair": [i, j],
                                "t": str(t), "cov": str(cov), "slice": str(slice_term),
                                "mix": str(mix), "ratio": ratio}
    res = {
        "label": label, "n_graphs": n_graphs, "n_pairs": n_pairs,
        "n_coeff_safe_pairs": n_coeff_safe,
        "n_slice_cov_positive": n_slice_pos,
        "n_cov_mu_positive": len(cov_pos),
        "n_cov_mu_zero": n_cov_zero,
        "n_cov_mu_zero_on_acyclic_graph": n_tree_pairs_zero,
        "n_pairs_skipped_degenerate": n_skipped_degenerate,
        "cov_mu_positive_sample": cov_pos[:20],
        "max_cov_mu": None if max_cov is None else {
            "cov": str(max_cov[0]), "cov_float": float(max_cov[0]), "n": max_cov[1],
            "edges": [list(e) for e in max_cov[2]], "pair": [max_cov[3], max_cov[4]],
            "t": str(max_cov[5])},
        "max_rho": None if max_rho is None else {
            "rho": str(max_rho[0]), "rho_float": max_rho[6], "n": max_rho[1],
            "edges": [list(e) for e in max_rho[2]], "pair": [max_rho[3], max_rho[4]],
            "t": str(max_rho[5]), "cov": str(max_rho[0])},
        "max_cov_mu_strictly_negative": None if max_cov_neg is None else {
            "cov": str(max_cov_neg[0]), "cov_float": float(max_cov_neg[0]), "n": max_cov_neg[1],
            "edges": [list(e) for e in max_cov_neg[2]], "pair": [max_cov_neg[3], max_cov_neg[4]],
            "t": str(max_cov_neg[5])},
        "max_rho_strictly_negative": None if max_rho_neg is None else {
            "rho": str(max_rho_neg[0]), "rho_float": max_rho_neg[6], "n": max_rho_neg[1],
            "edges": [list(e) for e in max_rho_neg[2]], "pair": [max_rho_neg[3], max_rho_neg[4]],
            "t": str(max_rho_neg[5]), "cov": str(max_rho_neg[0])},
        "max_slice_cov": None if max_slice_cov is None else {
            "cov": str(max_slice_cov[0]), "cov_float": float(max_slice_cov[0]),
            "n": max_slice_cov[1], "edges": [list(e) for e in max_slice_cov[2]],
            "pair": [max_slice_cov[3], max_slice_cov[4]], "k": max_slice_cov[5]},
        "top_closest_to_zero": sorted(heap_rel, key=lambda x: -x[0])[:topk],
        "decomp": None if not do_decomp else {
            "ratio_abs_max": decomp_stats["ratio_abs_max"],
            "ratio_abs_mean": (decomp_stats["ratio_abs_sum"] / decomp_stats["ratio_cnt"]
                               if decomp_stats["ratio_cnt"] else None),
            "n_pairs_decomp": decomp_stats["ratio_cnt"],
            "mix_positive": decomp_stats["mix_positive"],
            "mix_nonpositive": decomp_stats["mix_nonpositive"],
            "ratio_ge_one": decomp_stats["ratio_ge_one"],
            "ratio_abs_max_among_cov_negative": decomp_stats["ratio_neg_max"],
            "worst_ratio": decomp_stats["worst"],
            "worst_ratio_among_cov_negative": decomp_stats["worst_neg"],
            "by_t": {k: {"ratio_max": v["ratio_max"],
                         "ratio_max_cov_neg": v["ratio_max_cov_neg"],
                         "ratio_mean": (v["ratio_sum"] / v["cnt"]) if v["cnt"] else None,
                         "cnt": v["cnt"], "mix_pos": v["mix_pos"], "mix_nonpos": v["mix_nonpos"],
                         "worst_cov_neg": v["worst_cov_neg"]}
                     for k, v in decomp_by_t.items()}},
        "by_t": {k: {"max_cov_float": v["max_cov_float"], "max_rho_float": v["max_rho_float"],
                     "max_cov_neg_float": v["max_cov_neg_float"],
                     "max_rho_neg_float": v["max_rho_neg_float"],
                     "n_pos": v["n_pos"]} for k, v in by_t.items()},
        "seconds": round(time.time() - t0, 2),
    }
    return res


_PUSH_CNT = itertools.count()


def _push(heap, key, topk, payload):
    """按 key 保留 top-k（key 越大越"危险"）；用单调计数器打破平局，避免 dict 比较。"""
    item = (key, next(_PUSH_CNT), payload)
    if len(heap) < topk:
        heapq.heappush(heap, item)
    elif heap and key > heap[0][0]:
        heapq.heapreplace(heap, item)


def _upd_max(cur, cand):
    if cur is None or cand[0] > cur[0]:
        return cand
    return cur


def _rat(x: float) -> Fraction:
    return Fraction(x).limit_denominator(10 ** 6)


def var_bound_scan(graphs, label: str, tvals=TVALS, topk: int = 20) -> dict:
    """Var(|F|) <= E|F| 的判决（= sum_{e!=f} Cov <= sum_e p_e^2）。"""
    t0 = time.time()
    n_graphs = 0
    viol = []
    worst_ratio = None
    worst = None
    for (n, E) in graphs:
        if not E:
            continue
        ga = GraphAnalysis(n, E)
        R = ga.r
        n_graphs += 1
        for t in tvals:
            p, q = t.numerator, t.denominator
            pw_p = _pow_list(p, R)
            pw_q = _pow_list(q, R)
            Zh = eval_int(ga.f, p, q, R, pw_p, pw_q)
            if Zh == 0:
                continue
            s1 = sum(k * ga.f[k] * p ** k * q ** (R - k) for k in range(R + 1))
            s2 = sum(k * k * ga.f[k] * p ** k * q ** (R - k) for k in range(R + 1))
            E1 = Fraction(s1, Zh)
            E2 = Fraction(s2, Zh)
            var = E2 - E1 * E1
            gap = var - E1            # 应 <= 0
            ratio = float(var) / float(E1) if E1 != 0 else None
            if gap > 0:
                viol.append({"n": n, "edges": [list(e) for e in ga.edges],
                             "t": str(t), "var": str(var), "E": str(E1), "gap": str(gap)})
            if ratio is not None and (worst_ratio is None or ratio > worst_ratio):
                worst_ratio = ratio
                worst = {"n": n, "m": ga.m, "edges": [list(e) for e in ga.edges],
                         "t": str(t), "var": str(var), "E": str(E1),
                         "var_over_E": ratio, "gap": str(gap)}
    return {"label": label, "n_graphs": n_graphs, "n_t": len(tvals),
            "n_violations": len(viol), "violations_sample": viol[:topk],
            "max_var_over_E": worst_ratio,
            "worst_case": worst, "seconds": round(time.time() - t0, 2)}


# --------------------------------------------------------------------------------------
# 8. 非均匀权重：幂型射线对抗扫描（D-132）
# --------------------------------------------------------------------------------------

def weighted_ray_scan(graphs, label: str, n_rays: int = 8, amax: int = 3,
                      seed: int = 20261010, topk: int = 20) -> dict:
    """对 w_g = t^{a_g}（a_g ∈ [-amax, amax]）的射线，精确检验
       Delta_ef(t) = Z(t) Z_ef(t) - Z_e(t) Z_f(t) <= 0（等价于加权 arboreal gas 的 Cov<=0）。

       多项式全部整系数；系数级门（全非正 ==> 对一切 t>0 成立）+ 网格/argmax 精确复核。
    """
    rng = random.Random(seed)
    t0 = time.time()
    viol = []
    worst = None
    worst_val = None
    n_rays_done = 0
    n_pairs = 0
    n_coeff_safe = 0
    for (n, E) in graphs:
        if len(E) < 2 or len(E) > 18:
            continue
        ga = GraphAnalysis(n, E)
        if ga.r < 2:
            continue
        m = ga.m
        rays = []
        # (i) 角点型：a_g ∈ {-amax, 0, +amax}
        rays.append([rng.choice([-amax, 0, amax]) for _ in range(m)])
        rays.append([amax if g % 2 == 0 else -amax for g in range(m)])
        # (ii) 幂型：a_g = g 的线性/二次型（截断到 ±amax）
        rays.append([max(-amax, min(amax, g - m // 2)) for g in range(m)])
        rays.append([max(-amax, min(amax, (g * g) % (2 * amax + 1) - amax)) for g in range(m)])
        # (iii) 随机型
        while len(rays) < n_rays:
            rays.append([rng.randint(-amax, amax) for _ in range(m)])
        for a in rays:
            n_rays_done += 1
            # 统一指数框架（删环会改变各式的内部偏移，必须用同一 offset/length）
            SG = sum(-x for x in a if x < 0)
            L = 1 + sum(abs(x) for x in a)
            Zp = forest_poly(n, E, a, offset=SG, length=L)
            Zc: dict[int, np.ndarray] = {}
            for ei in range(m):
                ce = contract_seq(n, E, [ei])
                if ce is None:
                    Zc[ei] = np.zeros(L, dtype=np.int64)
                    continue
                sh = [a[g] for g in range(m) if g != ei]
                Zc[ei] = forest_poly(ce[0], ce[1], sh, offset=SG, length=L)
            for (i, j) in itertools.combinations(range(m), 2):
                n_pairs += 1
                cf = contract_seq(n, E, [i, j])
                if cf is None:
                    Zef = np.zeros(L, dtype=np.int64)
                else:
                    sh = [a[g] for g in range(m) if g not in (i, j)]
                    Zef = forest_poly(cf[0], cf[1], sh, offset=SG, length=L)
                # 统一移位 S：Delta_tilde = t^{2S} Delta
                A = safe_conv(Zp, Zef)
                B = safe_conv(Zc[i], Zc[j])
                LL = max(len(A), len(B))
                A2 = np.zeros(LL, dtype=A.dtype)
                B2 = np.zeros(LL, dtype=B.dtype)
                A2[: len(A)] = A
                B2[: len(B)] = B
                Dp = A2 - B2
                if np.all(np.array([int(x) for x in Dp]) <= 0):
                    n_coeff_safe += 1
                    continue
                # 精确求值：t = p/q
                deg = LL - 1
                for t in TVALS:
                    p, q = t.numerator, t.denominator
                    pw_p = _pow_list(p, deg)
                    pw_q = _pow_list(q, deg)
                    v = eval_int(Dp, p, q, deg, pw_p, pw_q)
                    if v > 0:
                        viol.append({"n": n, "edges": [list(e) for e in E],
                                     "pair": [i, j], "ray": a, "t": str(t),
                                     "delta_scaled": str(v)})
                    if worst_val is None or v > worst_val:
                        worst_val = v
                        worst = {"n": n, "m": m, "edges": [list(e) for e in E],
                                 "pair": [i, j], "ray": a, "t": str(t),
                                 "delta_scaled": str(v)}
    return {"label": label, "n_graphs_scanned": None, "n_rays": n_rays_done,
            "n_pair_ray_tests": n_pairs, "n_coeff_safe": n_coeff_safe,
            "n_violations": len(viol), "violations_sample": viol[:topk],
            "worst_case": worst, "seconds": round(time.time() - t0, 2)}


# --------------------------------------------------------------------------------------
# 9. 图族
# --------------------------------------------------------------------------------------

def atlas_graphs():
    """networkx graph_atlas_g：n <= 7 的全部非同构图（1253 个）。"""
    out = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        E = edges_of(G)
        out.append((n, E))
    return out


def atlas_connected(min_n=2, max_n=7):
    out = []
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n < min_n or n > max_n:
            continue
        if not nx.is_connected(G):
            continue
        out.append((n, edges_of(G)))
    return out


def named_graphs():
    out = []
    for n in range(3, 9):
        out.append((n, [(i, (i + 1) % n) for i in range(n)]))          # C_n
        out.append((n, [(i, j) for i in range(n) for j in range(i + 1, n)]))  # K_n
    out.append((5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]))
    out.append((6, norm_edges(nx.complete_bipartite_graph(3, 3).edges())))
    out.append((8, norm_edges(nx.complete_bipartite_graph(4, 4).edges())))
    out.append((8, norm_edges(nx.hypercube_graph(3).edges())))
    out.append((10, norm_edges(nx.petersen_graph().edges())))
    out.append((5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 2)]))   # 双三角共点(bowtie)
    out.append((6, norm_edges(nx.cycle_graph(6).edges()) + [(0, 3)]))    # theta-ish
    return out


def random_graphs(n_list, per_n=60, seed=777):
    rng = random.Random(seed)
    out = []
    for n in n_list:
        cnt = 0
        while cnt < per_n:
            p = rng.choice([0.25, 0.35, 0.5, 0.65, 0.8])
            G = nx.gnp_random_graph(n, p, seed=rng.randint(0, 10 ** 7))
            E = edges_of(G)
            if len(E) < 2:
                continue
            out.append((n, E))
            cnt += 1
    return out


# --------------------------------------------------------------------------------------
# 10. main
# --------------------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--stage", default="all")
    ap.add_argument("--out", default=OUT_JSON)
    args = ap.parse_args()

    t_start = time.time()
    res = {
        "meta": {
            "task": "R1316 GAP-50 混合引理：切片单调性 / 混合项 / Kahn 反例猎杀 / Var<=E",
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "arithmetic": "精确整数（numpy int64 + 越界转 bigint）；符号判决全部 Python int / Fraction；"
                          "float 仅用于定位候选 t，判决一律精确复核（D-121）",
            "quick": bool(args.quick),
        }
    }

    print("[1/6] anchors", flush=True)
    res["anchors"] = stage_anchors()
    print("   cycles_ok=", res["anchors"]["cycles_all_match"],
          " K4_ok=", res["anchors"]["K4"]["match"],
          " brute_ok=", res["anchors"]["brute_all_match"], flush=True)

    if args.quick:
        mono_graphs = atlas_graphs()[:400] + random_graphs([5, 6], per_n=10)
        pair_graphs = atlas_connected(2, 5) + random_graphs([6], per_n=6)
        var_graphs = atlas_graphs()[:400] + random_graphs([6, 7], per_n=10)
        w_graphs = atlas_connected(2, 5)[:40]
    else:
        mono_graphs = atlas_graphs() + random_graphs([8, 9], per_n=60) + named_graphs()
        pair_graphs = atlas_connected(2, 6) + atlas_connected(7, 7) + \
            random_graphs([8], per_n=60) + named_graphs()
        var_graphs = atlas_graphs() + random_graphs([8, 9, 10], per_n=40) + named_graphs()
        w_graphs = atlas_connected(2, 6)[:150]

    print("[2/6] monotonicity", flush=True)
    res["monotonicity"] = monotonicity_scan(mono_graphs, "atlas(n<=7)+random(n=8,9)+named")
    print("   violations=", res["monotonicity"]["n_violations"],
          " checks=", res["monotonicity"]["n_checks"],
          " min_gap=", res["monotonicity"]["min_margin_gap_float"], flush=True)

    print("[3/6] pair scan (Kahn hunt)", flush=True)
    res["pair_scan"] = pair_scan(pair_graphs, "connected atlas n<=7 + random n=8 + named",
                                 do_decomp=True)
    print("   cov_mu>0 =", res["pair_scan"]["n_cov_mu_positive"],
          " max_cov_float=", None if res["pair_scan"]["max_cov_mu"] is None
          else res["pair_scan"]["max_cov_mu"]["cov_float"], flush=True)

    print("[4/6] Var<=E", flush=True)
    res["var_bound"] = var_bound_scan(var_graphs, "atlas + random n<=10 + named")
    print("   violations=", res["var_bound"]["n_violations"],
          " max Var/E=", res["var_bound"]["max_var_over_E"], flush=True)

    print("[5/6] weighted ray scan", flush=True)
    res["weighted_ray"] = weighted_ray_scan(w_graphs, "connected atlas n<=6 (150)",
                                            n_rays=6 if args.quick else 8)
    print("   violations=", res["weighted_ray"]["n_violations"], flush=True)

    res["meta"]["seconds_total"] = round(time.time() - t_start, 2)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print("[6/6] wrote", args.out, "in", res["meta"]["seconds_total"], "s", flush=True)


if __name__ == "__main__":
    main()
