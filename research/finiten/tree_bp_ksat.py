# -*- coding: utf-8 -*-
"""R599 树骨架硬核边际 BP 递推 + 有界度 q_v 下界（Weitz 树）验证。

R598 已证 K_sat(G)=Σ_v[(α−q_v)/(α(1−α))]²，q_v = 硬核模型边际。本脚本：
  (1) 导出并验证树 BP 递推（含 (1−α) 顶点权重）：
      m_{i→j} = α Π_{k∈∂i∖j}(1−m_{k→i}) / [ (1−α) + α Π_{k∈∂i∖j}(1−m_{k→i}) ]，
      q_v = α Π_{k∈∂v}(1−m_{k→v}) / [ (1−α) + α Π_{k∈∂v}(1−m_{k→v}) ]，
      叶 m=α。树上精确。
  (2) 有界度下界（Weitz 树 + 消息 1−m_k ≥ 1−α ⟹）：
      q_v ≥ q_min := α(1−α)^{Δ−1}/(1+α(1−α)^{Δ−1})（星中心逐点取等）。
  (3) 故 K_sat(G) ≤ |V| / [(1−α)²(1+α(1−α)^{Δ−1})²] = |V|·C(α,Δ)。
用法: python research/finiten/tree_bp_ksat.py
"""
import sys
from fractions import Fraction
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
import json
from skeleton_ksat import K_sat_closed, independent_sets


def tree_bp_marginal(V, edges, alpha):
    """树上硬核 BP 精确边际 q_v（含 (1−α) 顶点权重）。"""
    n = len(V)
    adj = [[] for _ in range(n)]
    for (u, v) in edges:
        adj[u].append(v)
        adj[v].append(u)
    # 消息 m_{i->j}（双向键）
    directed = []
    for (u, v) in edges:
        directed.append((u, v))
        directed.append((v, u))
    msg = {d: alpha for d in directed}  # 初始化 = 叶值
    for _ in range(2 * n + 5):
        new = {}
        for (u, v) in directed:
            prod = Fraction(1)
            for w in adj[u]:
                if w != v:
                    prod *= (1 - msg[(w, u)])
            new[(u, v)] = alpha * prod / ((1 - alpha) + alpha * prod)
        msg = new
    q = {}
    for v in V:
        prod = Fraction(1)
        for w in adj[v]:
            prod *= (1 - msg[(w, v)])
        q[v] = alpha * prod / ((1 - alpha) + alpha * prod)
    return q


def q_exact(V, edges, alpha, v):
    """精确 q_v = Σ_{S indep ∋ v} w(S) / Σ_{S indep} w(S)。"""
    n = len(V)
    masks = independent_sets(V, edges)
    num = Fraction(0)
    den = Fraction(0)
    for m in masks:
        w = alpha ** m.bit_count() * (1 - alpha) ** (n - m.bit_count())
        den += w
        if (m >> v) & 1:
            num += w
    return num / den


def qmin(alpha, Delta):
    return alpha * (1 - alpha) ** (Delta - 1) / (1 + alpha * (1 - alpha) ** (Delta - 1))


def main():
    alpha = Fraction(2, 3)
    # 树骨架：路 P4/P5、星 star3、双星（两中心共享一叶）
    trees = {
        "P4": (list(range(4)), [(0, 1), (1, 2), (2, 3)]),
        "P5": (list(range(5)), [(0, 1), (1, 2), (2, 3), (3, 4)]),
        "star3": (list(range(4)), [(0, 1), (0, 2), (0, 3)]),
        "bistar": (list(range(5)), [(0, 1), (0, 2), (0, 3), (1, 4)]),
    }
    print("alpha = 2/3")
    print("=== 树 BP 边际 vs 精确枚举（应逐位一致）===")
    results = {"trees": {}, "bounds": {}}
    for name, (V, edges) in trees.items():
        q_bp = tree_bp_marginal(V, edges, alpha)
        maxerr = Fraction(0)
        for v in V:
            qe = q_exact(V, edges, alpha, v)
            err = abs(q_bp[v] - qe)
            maxerr = max(maxerr, err)
        ok = (maxerr == 0)
        results["trees"][name] = {"max_err": float(maxerr), "match": ok}
        print(f"  {name}: BP vs exact 最大差 {float(maxerr):.3e}  {'OK' if ok else 'FAIL'}")
    print()
    print("=== 有界度下界 q_v >= q_min(alpha,Delta)（含一般图）===")
    graphs = {
        "K2": (list(range(2)), [(0, 1)], 1),
        "K3": (list(range(3)), [(0, 1), (1, 2), (2, 0)], 2),
        "K4": (list(range(4)), [(i, j) for i in range(4) for j in range(i)], 3),
        "K5": (list(range(5)), [(i, j) for i in range(5) for j in range(i)], 4),
        "C4": (list(range(4)), [(i, (i + 1) % 4) for i in range(4)], 2),
        "star3": (list(range(4)), [(0, 1), (0, 2), (0, 3)], 3),
    }
    all_ok = True
    for name, (V, edges, Delta) in graphs.items():
        qm = qmin(alpha, Delta)
        minq = Fraction(1)
        for v in V:
            qe = q_exact(V, edges, alpha, v)
            minq = min(minq, qe)
        ok = (minq >= qm)
        all_ok &= ok
        results["bounds"][name] = {"q_min_bound": float(qm), "min_q_actual": float(minq),
                                    "Delta": Delta, "ok": ok}
        print(f"  {name} (Δ={Delta}): q_min_bound={float(qm):.5f}  min_q_actual="
              f"{float(minq):.5f}  {'OK' if ok else 'FAIL'}")
    # K_sat 上界验证
    print()
    print("=== K_sat 有界度上界：K_sat <= |V|/[(1−α)²(1+α(1−α)^{Δ−1})²] ===")
    for name, (V, edges, Delta) in graphs.items():
        ks = K_sat_closed(V, edges, alpha)
        C = Fraction(1) / ((1 - alpha) ** 2 * (1 + alpha * (1 - alpha) ** (Delta - 1)) ** 2)
        bound = len(V) * C
        ok = (ks <= bound)
        all_ok &= ok
        results["bounds"][name]["K_sat"] = float(ks)
        results["bounds"][name]["K_sat_bound"] = float(bound)
        print(f"  {name}: K_sat={float(ks):.4f} <= {len(V)}*{float(C):.4f}="
              f"{float(bound):.4f}  {'OK' if ok else 'FAIL'}")
    print(f"\n{'全部通过' if all_ok else '存在失配'}")

    out = out_path("finiten", "tree_bp_ksat.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump({"alpha": float(alpha), **results, "all_ok": all_ok},
                  f, ensure_ascii=False, indent=2)
    print(f"落盘 {out}")


if __name__ == "__main__":
    main()
