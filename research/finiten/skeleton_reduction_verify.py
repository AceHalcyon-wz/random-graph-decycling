# -*- coding: utf-8 -*-
"""R608 骨架归约 R595-A（K_H ≤ K_sat(skel(H))）的扩展验证 + L1 常数 C 精化。

直接比较 K_H（森林模型敏感度）与 K_sat(skel(H))（骨架独立集敏感度），
覆盖更多簇（含 double-theta / 五环 theta 变体），检验 R595-A 的普适性；
同时汇总 gap/min δ 的比值以精化 L1 常数 C。

用法: python research/finiten/skeleton_reduction_verify.py
"""
import sys
from fractions import Fraction
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
import json
from cluster_sensitivity import K_H, theta, triangle_theta, square_theta
from skeleton_ksat import K_sat_brute


def triple_theta():
    """3 分支顶点 0,1,2；0-1 三条长2路、1-2 两条、2-0 两条（非均匀 theta 变体）。"""
    V = list(range(10))
    edges = [(0, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1),  # 0-1 三条
             (1, 6), (6, 2), (1, 7), (7, 2),                 # 1-2 两条
             (2, 8), (8, 0), (2, 9), (9, 0)]                 # 2-0 两条
    return V, edges


def main():
    alpha = Fraction(2, 3)
    cases = {
        "theta_q2": (theta(2), [(0, 1)]),
        "theta_q3": (theta(3), [(0, 1)]),
        "theta_q4": (theta(4), [(0, 1)]),
        "theta_q5": (theta(5), [(0, 1)]),
        "triangle_theta": (triangle_theta(), [(0, 1), (1, 2), (2, 0)]),
        "square_theta": (square_theta(), [(0, 1), (1, 2), (2, 3), (3, 0)]),
        "triple_theta": (triple_theta(), [(0, 1), (1, 2), (2, 0)]),
    }
    print("alpha = 2/3")
    print(f"{'cluster':16s}{'K_H':>9s}{'K_sat(skel)':>12s}{'K_H<=K_sat':>11s}")
    results = {}
    all_ok = True
    for name, ((V, edges), skel_edges) in cases.items():
        kh = K_H(V, edges, alpha=alpha, verbose=False)[0]
        ks = K_sat_brute(list(range(len(skel_edges) + (2 if name.startswith('theta') else 3 - 3))),
                         skel_edges, alpha) if False else None
        # 骨架 = 分支顶点（编号 0..B-1）+ 骨架边
        B = {2: 2, 3: 2, 4: 2, 5: 2}.get(0, 0) if False else None
        # 直接：骨架顶点数 = 分支顶点数
        nB = 2 if name.startswith("theta") else (3 if name == "triangle_theta" or name == "triple_theta" else 4)
        SV = list(range(nB))
        ks = K_sat_brute(SV, skel_edges, alpha)
        ok = (kh <= ks)
        all_ok &= ok
        results[name] = {"K_H": float(kh), "K_sat": float(ks), "ok": ok, "nB": nB}
        print(f"{name:16s}{float(kh):9.4f}{float(ks):12.4f}{str(ok):>11s}")
    print(f"\n{'R595-A (K_H ≤ K_sat) 全部成立' if all_ok else '存在违例!'}")
    out = out_path("finiten", "skeleton_reduction_verify.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump({"alpha": float(alpha), "results": results, "all_ok": all_ok},
                  f, ensure_ascii=False, indent=2)
    print(f"落盘 {out}")


if __name__ == "__main__":
    main()
