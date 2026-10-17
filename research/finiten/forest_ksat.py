# -*- coding: utf-8 -*-
"""R602 K_H 一般闭式（R598 推广到一般森林模型）+ 骨架归约单调性验证。

R598 只对「独立集模型」（饱和骨架）证了 K_sat = Σ_v[(α−q_v)/(α(1−α))]²。
本脚本证明同一因式分解 g(σ_v)=h(x_v)h(y_v) 对**任意森林模型**成立，故

  定理 R602-A（K_H 一般闭式）：
    K_H = Σ_v [(α − q_v)/(α(1−α))]² ，q_v = P(v∈S | S 诱导 H 的子图为森林)。

并把 R595-A 骨架归约 K_H ≤ K_sat(skel(H)) 约化为单调性
  q_v(forest in H) ≥ q_v(independent in skel(H))，
数值验证该单调性（theta/triangle-theta/square-theta）。

用法: python research/finiten/forest_ksat.py
"""
import sys
from fractions import Fraction
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
import json
from cluster_sensitivity import K_H, theta, triangle_theta, square_theta, is_forest


def forest_marginals(V, edges, alpha):
    """q_v = P(v∈S | S 诱导森林)，精确 Fraction。"""
    n = len(V)
    forests = [m for m in range(1 << n)
               if is_forest(V, edges, [i for i in range(n) if (m >> i) & 1])]
    den = sum(Fraction(1) * alpha ** m.bit_count() * (1 - alpha) ** (n - m.bit_count())
              for m in forests)
    q = {}
    for v in V:
        num = sum(Fraction(1) * alpha ** m.bit_count() * (1 - alpha) ** (n - m.bit_count())
                  for m in forests if (m >> v) & 1)
        q[v] = num / den
    return q


def K_H_closed(V, edges, alpha):
    """闭式 K_H = Σ_v[(α−q_v)/(α(1−α))]²。"""
    q = forest_marginals(V, edges, alpha)
    return sum(((alpha - q[v]) / (alpha * (1 - alpha))) ** 2 for v in V)


def main():
    alpha = Fraction(2, 3)
    cases = {
        "theta_q2": theta(2),
        "theta_q3": theta(3),
        "theta_q4": theta(4),
        "triangle_theta": triangle_theta(),
        "square_theta": square_theta(),
    }
    print("alpha = 2/3")
    print(f"{'graph':16s} {'K_H(brute)':>11s} {'K_H(closed)':>12s} {'match':>6s}")
    results = {}
    all_match = True
    for name, (V, edges) in cases.items():
        kb = K_H(V, edges, alpha=alpha, verbose=False)[0]
        kc = K_H_closed(V, edges, alpha)
        ok = (kb == kc)
        all_match &= ok
        results[name] = {"brute": float(kb), "closed": float(kc), "match": ok}
        print(f"{name:16s} {float(kb):11.5f} {float(kc):12.5f} {str(ok):>6s}")

    # 骨架归约单调性：q_v(forest in H) >= q_v(independent in skel(H))
    print("\n=== R595-A 骨架归约 ⟺ 单调性 q_v(forest)≥q_v(skel indep) ===")
    from skeleton_ksat import independent_sets
    def q_indep(V, edges, alpha, v):
        n = len(V)
        masks = independent_sets(V, edges)
        den = sum(Fraction(1) * alpha ** m.bit_count() * (1 - alpha) ** (n - m.bit_count())
                  for m in masks)
        num = sum(Fraction(1) * alpha ** m.bit_count() * (1 - alpha) ** (n - m.bit_count())
                  for m in masks if (m >> v) & 1)
        return num / den

    # theta 骨架 = K_2（单边 0-1）；triangle 骨架 = K_3；square 骨架 = C_4
    skels = {
        "theta_q3": (list(range(2)), [(0, 1)]),
        "triangle_theta": (list(range(3)), [(0, 1), (1, 2), (2, 0)]),
        "square_theta": (list(range(4)), [(i, (i + 1) % 4) for i in range(4)]),
    }
    mono_ok = True
    for name in ("theta_q3", "triangle_theta", "square_theta"):
        V, edges = cases[name]
        # 森林边际（分支顶点 = 前 |B| 个）
        qf = forest_marginals(V, edges, alpha)
        SV, SEdges = skels[name]
        B = len(SV)
        all_ge = True
        for v in range(B):  # 分支顶点编号 0..B-1
            qi = q_indep(SV, SEdges, alpha, v)
            if qf[v] < qi:
                all_ge = False
        mono_ok &= all_ge
        print(f"  {name}: 分支顶点 q_v(forest) >= q_v(skel indep)? {all_ge}")
        for v in range(min(B, 4)):
            qi = q_indep(SV, SEdges, alpha, v)
            print(f"    v={v}: q_forest={float(qf[v]):.4f}  q_skel={float(qi):.4f}  "
                  f"{'OK' if qf[v] >= qi else 'FAIL'}")

    print(f"\n{'K_H 闭式=蛮力全匹配' if all_match else 'K_H 失配'}；"
          f"{'骨架归约单调性全过' if mono_ok else '单调性失败'}")
    out = out_path("finiten", "forest_ksat.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump({"alpha": float(alpha), "cases": results,
                   "all_match": all_match, "mono_ok": mono_ok},
                  f, ensure_ascii=False, indent=2)
    print(f"落盘 {out}")


if __name__ == "__main__":
    main()
