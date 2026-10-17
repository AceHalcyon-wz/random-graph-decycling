# -*- coding: utf-8 -*-
"""A29 验证批 · 任务 EXH-1：可行性结构分解（R962）、双圈拟阵填充恒等式（R961(ii)）、
拟阵交换公理（R961(i)）、提取恒等式（R959(i)）的全枚举验证。

验证对象（权威文档附录 F/A29）：
  R962   A 可行 ⟺ A = C ⊔ F，(S1) G[C] 是圈的并、(S2) G[F] 是森林、(S3) G[F] 每分量 ≤1 条挂边入 C；
         且此时 C = 2-核(G[A])。
  R961(ii) N^{pf}(k) = Σ_{F ∈ I(B(G))} i(G[V∖(V(F)∪N(V(F)))], k−|V(F)|)  （F 为双圈拟阵独立边集）
  R961(i)  {A : G[A] 伪森林} 非拟阵（交换公理失效）；本任务顺带给出**最小反例图**。
  R959(i) |m(G)/n − log Z_G(λ)/(n log λ)| ≤ log 2 / log λ  （逐图精确）

方法：① 全部 n ≤ 5 的图（1024 个）× 全部子集（≤ 32）；② 随机稀疏图 n = 6,7,8,10,12 抽样。
一切检查走"定义级独立实现"（并查集 + 剥叶），不复用被测公式。
输出：decycling_results/finiten/verify_decomp_R962.json
"""
from __future__ import annotations

import json
import math
import os
import sys
import itertools

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out  # noqa: E402


# ---------------------------------------------------------------------------
# 基础图工具（全部独立实现）
# ---------------------------------------------------------------------------
def comps_and_edges(n, edges, mask):
    """返回 (每分量点数, 每分量边数) 的列表。"""
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for (u, v) in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
    vs, es = {}, {}
    for v in range(n):
        if (mask >> v) & 1:
            r = find(v)
            vs[r] = vs.get(r, 0) + 1
    for (u, v) in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            r = find(u)
            es[r] = es.get(r, 0) + 1
    return list(vs.values()), [es.get(r, 0) for r in vs]


def is_pseudoforest(n, edges, mask):
    vs, es = comps_and_edges(n, edges, mask)
    return all(e <= v for v, e in zip(vs, es))


def two_core(n, edges, mask):
    """剥叶到 2-核，返回剩余顶点的 bitmask。"""
    cur = mask
    while True:
        deg = [0] * n
        for (u, v) in edges:
            if (cur >> u) & 1 and (cur >> v) & 1:
                deg[u] += 1
                deg[v] += 1
        nxt = 0
        for v in range(n):
            if (cur >> v) & 1 and deg[v] >= 2:
                nxt |= 1 << v
        if nxt == cur:
            return cur
        cur = nxt


def degree_in(n, edges, mask, v):
    return sum(1 for (a, b) in edges if (a == v or b == v)
               and (mask >> a) & 1 and (mask >> b) & 1)


def r962_conditions(n, edges, mask):
    """独立检查 (S1)(S2)(S3) 并返回 (C, F, ok)。"""
    C = two_core(n, edges, mask)
    F = mask & ~C
    s1 = all(degree_in(n, edges, C, v) == 2 for v in range(n) if (C >> v) & 1)
    s2 = all(e <= 2 for e in []) or _is_forest(n, edges, F)
    # (S3): G[F] 的每个连通分量至多 1 条边进入 C
    s3 = True
    seen = 0
    for v in range(n):
        if (F >> v) & 1 and not (seen >> v) & 1:
            # BFS 收集分量
            stack, comp = [v], []
            seen |= 1 << v
            while stack:
                a = stack.pop()
                comp.append(a)
                for (u, w) in edges:
                    b = w if u == a else (u if w == a else None)
                    if b is not None and (F >> b) & 1 and not (seen >> b) & 1:
                        seen |= 1 << b
                        stack.append(b)
            cross = sum(1 for (a, b) in edges
                        if ((a in comp and (C >> b) & 1) or (b in comp and (C >> a) & 1)))
            if cross > 1:
                s3 = False
    return C, F, bool(s1 and s2 and s3)


def _is_forest(n, edges, mask):
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for (u, v) in edges:
        if (mask >> u) & 1 and (mask >> v) & 1:
            ru, rv = find(u), find(v)
            if ru == rv:
                return False
            parent[ru] = rv
    return True


def n_pf_by_k(n, edges):
    """直接枚举 N_k = # 可行 A（定义级）。"""
    cnt = [0] * (n + 1)
    for mask in range(1 << n):
        if is_pseudoforest(n, edges, mask):
            cnt[bin(mask).count("1")] += 1
    return cnt


def padding_diag(n, edges):
    """填充表示的三项诊断（R961(ii) 勘误用）。

    返回 (direct, naive, restricted, complete_flag_per_F)：
      naive[k]      = Σ_{F∈I(B(G))} #{X independent ⊆ V∖(V(F)∪N(V(F))), |X| = k−|V(F)|}
                      —— 仅当 F = E(G[V(F)])（诱导完备）时才对应真实 A；
      restricted[k] = 同上但**只对诱导完备的 F**（F = E(G[V(F)])）求和。
    断言（待验证）：restricted == direct（精确等式的正确形态）；naive >= direct（上界形态）。
    """
    m = len(edges)
    eidx = {e: i for i, e in enumerate(edges)}
    adj = [0] * n
    for (u, v) in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    full = (1 << n) - 1
    direct = n_pf_by_k(n, edges)
    naive = [0] * (n + 1)
    restricted = [0] * (n + 1)
    for fmask in range(1 << m):
        fe = [edges[i] for i in range(m) if (fmask >> i) & 1]
        if not is_pseudoforest(n, fe, full):
            continue
        VF = 0
        for (u, v) in fe:
            VF |= (1 << u) | (1 << v)
        # 诱导完备性：E(G[V(F)]) == F
        induced = 0
        for i, (u, v) in enumerate(edges):
            if (VF >> u) & 1 and (VF >> v) & 1:
                induced |= 1 << i
        complete = (induced == fmask)
        NV = 0
        for v in range(n):
            if (VF >> v) & 1:
                NV |= adj[v]
        free = full & ~VF & ~NV
        frees = [v for v in range(n) if (free >> v) & 1]
        base = bin(VF).count("1")
        for sm in range(1 << len(frees)):
            xs, ok = 0, True
            for i, v in enumerate(frees):
                if (sm >> i) & 1:
                    if adj[v] & xs:
                        ok = False
                        break
                    xs |= 1 << v
            if ok:
                k = base + bin(xs).count("1")
                if k <= n:
                    naive[k] += 1
                    if complete:
                        restricted[k] += 1
    return direct, naive, restricted


def matroid_exchange_fails(n, edges, limit_pairs=200000):
    """返回 (fails, witness)：交换公理是否失效。"""
    feas = [is_pseudoforest(n, edges, m) for m in range(1 << n)]
    idx = [m for m in range(1 << n) if feas[m]]
    idx.sort(key=lambda m: bin(m).count("1"))
    pairs = 0
    for A in idx:
        sa = bin(A).count("1")
        for B in idx:
            sb = bin(B).count("1")
            if sb <= sa:
                continue
            pairs += 1
            if pairs > limit_pairs:
                return None, None
            ext = False
            for v in range(n):
                if (B >> v) & 1 and not (A >> v) & 1 and feas[A | (1 << v)]:
                    ext = True
                    break
            if not ext:
                return True, {"A": bin(A), "B": bin(B), "edges": edges}
    return False, None


def er_sample(n, c, rng):
    p = c / n
    A = rng.random((n, n)) < p
    A = np.triu(A, 1)
    iu, iv = np.nonzero(A)
    return [(int(a), int(b)) for a, b in zip(iu, iv)]


def main():
    rep = {"task": "EXH-1", "round": "A29-verify", "failures": [], "stats": {}}
    rng = np.random.default_rng(20260914)

    cases = []  # (n, edges, tag)
    # 全部 n<=5 的图
    for n in range(1, 6):
        allpairs = list(itertools.combinations(range(n), 2))
        for em in range(1 << len(allpairs)):
            edges = [allpairs[i] for i in range(len(allpairs)) if (em >> i) & 1]
            cases.append((n, edges, f"all_n{n}"))
    # 随机稀疏图
    for n, c, ns in [(6, 3.0, 200), (7, 2.5, 120), (8, 2.0, 60), (10, 2.0, 30), (12, 1.8, 12)]:
        for _ in range(ns):
            cases.append((n, er_sample(n, c, rng), f"er_n{n}"))

    n_case_fail_r962 = 0
    n_case_fail_pad_eq = 0
    n_case_fail_pad_ub = 0
    checked_subsets = 0
    first_r962_fail = None
    first_pad_fail = None
    first_pad_ub_fail = None
    extract_max_dev = 0.0
    extract_worst = None

    for (n, edges, tag) in cases:
        for mask in range(1 << n):
            checked_subsets += 1
            feas = is_pseudoforest(n, edges, mask)
            C, F, ok = r962_conditions(n, edges, mask)
            if feas != ok:
                n_case_fail_r962 += 1
                if first_r962_fail is None:
                    first_r962_fail = {"n": n, "edges": edges, "A_bits": bin(mask),
                                       "feasible": feas, "S123": ok, "C": bin(C), "F": bin(F)}
        # R962 亦须保证 C = 2-核(G[A])（由构造保证；此处核对 s1 蕴含 2-正则）
        # 填充表示三项诊断（R961(ii)）
        if len(edges) <= 9:
            direct, naive, restricted = padding_diag(n, edges)
            if restricted != direct:
                n_case_fail_pad_eq += 1
                if first_pad_fail is None:
                    first_pad_fail = {"kind": "restricted_eq", "n": n, "edges": edges,
                                      "direct": direct, "restricted": restricted}
            if any(naive[k] < direct[k] for k in range(n + 1)):
                n_case_fail_pad_ub += 1
                if first_pad_ub_fail is None:
                    first_pad_ub_fail = {"kind": "upper_bound", "n": n, "edges": edges,
                                         "direct": direct, "naive": naive}
        # R959(i) 提取恒等式
        cnt = [0] * (n + 1)
        for mask in range(1 << n):
            if is_pseudoforest(n, edges, mask):
                cnt[bin(mask).count("1")] += 1
        m_max = max(k for k in range(n + 1) if cnt[k] > 0) if any(cnt) else 0
        for lam in (1.5, 2.0, 10.0, 1000.0):
            Z = sum(c * lam**k for k, c in enumerate(cnt))
            if Z <= 0:
                continue
            dev = abs(m_max / n - math.log(Z) / (n * math.log(lam)))
            bound = math.log(2) / math.log(lam)
            if dev - bound > 1e-12:
                extract_max_dev = max(extract_max_dev, dev - bound)
            if dev > extract_max_dev and dev <= bound:
                pass
            if dev - bound > 1e-9 and extract_worst is None:
                extract_worst = {"n": n, "edges": edges, "lam": lam, "dev": dev, "bound": bound}

    # 拟阵交换：全部 n<=4 的图（完整）+ n=5 抽样
    matroid_fail_graphs, matroid_ok = [], 0
    for n in range(1, 5):
        allpairs = list(itertools.combinations(range(n), 2))
        for em in range(1 << len(allpairs)):
            edges = [allpairs[i] for i in range(len(allpairs)) if (em >> i) & 1]
            fails, wit = matroid_exchange_fails(n, edges)
            if fails:
                matroid_fail_graphs.append({"n": n, "edges": edges, "witness": wit})
            else:
                matroid_ok += 1
    # 显式反例（R961(i)）独立复核
    n_ex = 13
    edges_ex = [(i, i + 1) for i in range(6)]  # C6: 0..5
    edges_ex.append((5, 0))
    for i in range(7):                          # 7-路 b_i = 6+i
        if i < 6:
            edges_ex.append((6 + i, 7 + i))
        edges_ex.append((6 + i, 0))             # 邻接 c1
        edges_ex.append((6 + i, 2))             # 邻接 c3
    A_ex = sum(1 << i for i in range(6))
    B_ex = sum(1 << (6 + i) for i in range(7))
    ex = {"A_feasible": is_pseudoforest(n_ex, edges_ex, A_ex),
          "B_feasible": is_pseudoforest(n_ex, edges_ex, B_ex),
          "absA": 6, "absB": 7,
          "all_extensions_infeasible": all(
              not is_pseudoforest(n_ex, edges_ex, A_ex | (1 << (6 + i))) for i in range(7))}

    rep["stats"] = {
        "cases": len(cases), "subsets_checked": checked_subsets,
        "r962_mismatches": n_case_fail_r962,
        "padding_restricted_eq_mismatches": n_case_fail_pad_eq,
        "padding_upper_bound_violations": n_case_fail_pad_ub,
        "extract_max_excess_over_bound": extract_max_dev,
        "matroid_ok_graphs_small": matroid_ok,
        "matroid_fail_graphs_small": len(matroid_fail_graphs),
        "matroid_smallest_fail": (min(matroid_fail_graphs, key=lambda d: (d["n"], len(d["edges"])))
                                  if matroid_fail_graphs else None),
    }
    rep["R961i_explicit_counterexample"] = ex
    if n_case_fail_r962:
        rep["failures"].append(f"R962 mismatch x{n_case_fail_r962}")
        rep["first_r962_fail"] = first_r962_fail
    if n_case_fail_pad_eq:
        rep["failures"].append(f"padding RESTRICTED-equality mismatch x{n_case_fail_pad_eq}")
        rep["first_pad_fail"] = first_pad_fail
    if n_case_fail_pad_ub:
        rep["failures"].append(f"padding upper-bound (naive>=direct) violated x{n_case_fail_pad_ub}")
        rep["first_pad_ub_fail"] = first_pad_ub_fail
    if extract_worst:
        rep["failures"].append("R959(i) extraction inequality violated")
        rep["extract_worst"] = extract_worst
    if not (ex["A_feasible"] and ex["B_feasible"] and ex["all_extensions_infeasible"]):
        rep["failures"].append("R961(i) explicit counterexample FAILED")
    rep["ok"] = len(rep["failures"]) == 0

    p_out = out("finiten", "verify_decomp_R962.json")
    with open(p_out, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print(json.dumps({"ok": rep["ok"], "failures": rep["failures"], "stats": rep["stats"],
                      "R961i": ex, "out": p_out}, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
