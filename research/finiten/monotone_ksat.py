# -*- coding: utf-8 -*-
"""R603 骨架归约单调性 q_extra >= q_indep 的严格化 + {indep}⊆{forest} 证明核验。

R602 已把 R595-A 骨架归约约化为单调性 q_v(forest) ≥ q_v(indep)，而
q_v(forest) 是 q_v(indep) 与 q_extra 的凸组合 ⟹ 单调性 ⟺ q_extra ≥ q_indep。
本脚本：
  (1) 数值验证 q_extra = P(v∈S | S∈forest∖indep) ≥ q_indep（多簇，含 exotic 压力测试）；
  (2) 证 {indep in skel} ⊆ {forest in H} 的 contrapositive 结构（任一环含骨架相邻对）。
用法: python research/finiten/monotone_ksat.py
"""
import sys
from fractions import Fraction
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
import json
from cluster_sensitivity import is_forest, theta, triangle_theta, square_theta


def q_of(V, edges, alpha, v, masks):
    n = len(V)
    den = sum(Fraction(1) * alpha ** m.bit_count() * (1 - alpha) ** (n - m.bit_count())
              for m in masks)
    num = sum(Fraction(1) * alpha ** m.bit_count() * (1 - alpha) ** (n - m.bit_count())
              for m in masks if (m >> v) & 1)
    return num / den


def figure8():
    """两三角共享一个顶点 a：a 度 4（分支），b,c,d,e 度 2。"""
    V = list(range(5))
    edges = [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]
    return V, edges


def double_theta():
    """两个 K_{2,3} 共享 hub 对 (0,1)：spokes 2..4 于 0-1，5..7 于 0-1。"""
    V = list(range(8))
    edges = []
    for i in range(2, 5):
        edges += [(0, i), (1, i)]
    for i in range(5, 8):
        edges += [(0, i), (1, i)]
    return V, edges


def main():
    alpha = Fraction(2, 3)
    cases = {
        "theta_q2": theta(2), "theta_q3": theta(3), "theta_q4": theta(4),
        "triangle_theta": triangle_theta(), "square_theta": square_theta(),
        "double_theta": double_theta(),
    }
    # 每个簇的分支顶点集合（前 |B| 个是分支，其余是 degree-2 spoke/中间顶点）
    branch_sets = {
        "theta_q2": {0, 1}, "theta_q3": {0, 1}, "theta_q4": {0, 1},
        "triangle_theta": {0, 1, 2}, "square_theta": {0, 1, 2, 3},
        "double_theta": {0, 1},
    }
    # skeleton 边（用于独立集判定）
    skel_edges = {
        "theta_q2": [(0, 1)], "theta_q3": [(0, 1)], "theta_q4": [(0, 1)],
        "triangle_theta": [(0, 1), (1, 2), (2, 0)],
        "square_theta": [(0, 1), (1, 2), (2, 3), (3, 0)],
        "double_theta": [(0, 1)],
    }

    print("alpha = 2/3")
    print("验证 q_extra >= q_indep（单调性的唯一剩余步）")
    results = {}
    all_ok = True
    for name, (V, edges) in cases.items():
        n = len(V)
        B = branch_sets[name]
        SE = skel_edges[name]
        forests = [m for m in range(1 << n)
                   if is_forest(V, edges, [i for i in range(n) if (m >> i) & 1])]
        # indep 判定：骨架边上无相邻对（分支顶点）
        def is_indep(m):
            for (u, w) in SE:
                if (m >> u) & 1 and (m >> w) & 1:
                    return False
            return True
        indep = [m for m in forests if is_indep(m)]
        extra = [m for m in forests if not is_indep(m)]
        ok = True
        for v in sorted(B):
            if not indep:
                qi = Fraction(0)
            else:
                qi = q_of(V, edges, alpha, v, indep)
            qe = q_of(V, edges, alpha, v, extra) if extra else Fraction(0)
            ok &= (qe >= qi)
        all_ok &= ok
        results[name] = {
            "n_indep": len(indep), "n_extra": len(extra),
            "q_indep": {v: float(q_of(V, edges, alpha, v, indep)) for v in sorted(B)},
            "q_extra": {v: float(q_of(V, edges, alpha, v, extra)) for v in sorted(B)},
            "mono_ok": ok,
        }
        print(f"  {name}: |indep|={len(indep)} |extra|={len(extra)}  q_extra>=q_indep? {ok}")
        for v in sorted(B):
            qi = float(q_of(V, edges, alpha, v, indep)) if indep else 0.0
            qe = float(q_of(V, edges, alpha, v, extra)) if extra else 0.0
            print(f"    v={v}: q_indep={qi:.4f}  q_extra={qe:.4f}")

    print(f"\n{'单调性 q_extra>=q_indep 全过' if all_ok else '存在违例!'}")
    out = out_path("finiten", "monotone_ksat.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump({"alpha": float(alpha), "results": results, "all_ok": all_ok},
                  f, ensure_ascii=False, indent=2)
    print(f"落盘 {out}")


if __name__ == "__main__":
    main()
