# -*- coding: utf-8 -*-
"""R606 census ρ<1 的严格化尝试：T~² 正性 + Collatz–Wielandt 证书。

思路：T~ = w_A·I − w_B·N（选择部 − 负和部，R560），T~² = 两次「选择−负和」，
负号相消 ⟹ T~² 或为正算子。若 T~_M² 非负（逐条目 ≥0），则
  Collatz–Wielandt：ρ(T~²) ≤ max_i (T~²x)_i/x_i 对任意 x>0 成立（严格上界）。
故找正向量 x（如幂迭代 T~² 的本征向量或 x=1）得 ρ(T~²) 的**严格**证书；
ρ(T~)=√ρ(T~²) < 1 即被严格证明（对离散化算子）。

用法: python research/finiten/census_t2_positive.py [c] [M] [N] [iters]
"""
import sys, json
import numpy as np
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
from research.finiten.census_absrho import build_matrix


def main():
    c = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    N = int(sys.argv[3]) if len(sys.argv) > 3 else (1 << 16)
    iters = int(sys.argv[4]) if len(sys.argv) > 4 else 120

    rng = np.random.default_rng(0)
    T = build_matrix(rng, c, M, N, iters, absflag=False)

    T2 = T @ T
    minT2 = T2.min()
    neg_frac = float((T2 < 0).mean())
    print(f"c={c} M={M} N={N} iters={iters}:")
    print(f"  T~² min entry = {minT2:.6f}, 负条目占比 = {neg_frac:.4f}")
    rho2_direct = max(abs(z) for z in np.linalg.eigvals(T2))
    print(f"  rho(T~²) 直接对角化 = {rho2_direct:.4f} (= rho(T~)^2 = "
          f"{np.sqrt(rho2_direct):.4f}^2)")

    # 若 T~² 正，用 Collatz–Wielandt 严格证书
    if minT2 >= -1e-12:
        T2pos = np.maximum(T2, 0.0)
        # x = 1（常向量）
        x1 = np.ones(M)
        rho_ub_1 = (T2pos @ x1).max()
        # x = 幂迭代本征向量
        x = np.ones(M)
        for _ in range(2000):
            x = T2pos @ x
            x = x / x.max()
        rho_ub_pi = ((T2pos @ x) / x).max()
        print(f"  [CW 证书] ρ(T~²) ≤ max_i (T~²·1)_i = {rho_ub_1:.4f}")
        print(f"  [CW 证书] ρ(T~²) ≤ max_i (T~²·x_pi)_i/x_pi = {rho_ub_pi:.4f}")
        print(f"  ⟹ ρ(T~) ≤ √{min(rho_ub_1, rho_ub_pi):.4f} = "
              f"{np.sqrt(min(rho_ub_1, rho_ub_pi)):.4f}")
        res = {"c": c, "M": M, "N": N, "iters": iters,
               "T2_min": float(minT2), "neg_frac": neg_frac,
               "rho2_direct": float(rho2_direct),
               "cw_ub_1": float(rho_ub_1), "cw_ub_pi": float(rho_ub_pi),
               "rho_ub": float(np.sqrt(min(rho_ub_1, rho_ub_pi)))}
    else:
        print("  T~² 非正（含负条目）⟹ Collatz–Wielandt 不可直接用")
        res = {"c": c, "M": M, "N": N, "iters": iters,
               "T2_min": float(minT2), "neg_frac": neg_frac,
               "rho2_direct": float(rho2_direct), "cw_available": False}
    p = out_path("finiten", "census_t2_positive.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
