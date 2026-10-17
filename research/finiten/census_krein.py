# -*- coding: utf-8 -*-
"""R611 Krein 空间 / J-contraction 检验：T~ 是否对某签名 J 为 J-contraction。

若存在签名 J（对角 ±1）使 T~^T J T~ ≤ J（J-contraction），则 T~ 在 J-正锥上
谱半径 <1（Krein 空间谱定理）——census ρ<1 的真符号感知工具（审查 XIX 唯一
未试标准工具）。本脚本用本征函数符号结构作候选 J，检验 J−T~^T J T~ 是否 PSD。

用法: python research/finiten/census_krein.py [c] [M] [N] [iters]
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

    # 顶本征向量（右）
    evals, evecs = np.linalg.eig(T)
    idx = np.argsort(-np.abs(evals))
    g = evecs[:, idx[0]].real

    # 候选 J：本征函数符号（近常负 + 窄正带）
    Jsign = np.sign(g)
    Jsign[Jsign == 0] = 1
    J = np.diag(Jsign)

    # J-contraction 检验：A = J - T^T J T 是否 PSD？
    A = J - T.T @ J @ T
    evA = np.linalg.eigvalsh((A + A.T) / 2)  # 对称化（J 对称、T^T J T 不对称故用对称部）
    min_ev = evA.min()
    print(f"c={c} M={M}:")
    print(f"  本征函数符号: +1 占比 = {float((Jsign>0).mean()):.4f}, "
          f"-1 占比 = {float((Jsign<0).mean()):.4f}")
    print(f"  A = J - T^T J T 对称部最小本征值 = {min_ev:.5f}")
    print(f"  {'PSD (J-contraction 成立!)' if min_ev >= -1e-6 else '非 PSD (朴素 J 失败)'}")

    # 尝试：J 取「近常负」结构（大部分 −1、窄正带 +1）
    # 用顶本征向量的分位阈值
    thr = np.quantile(g, 0.7)
    J2sign = np.where(g > thr, 1.0, -1.0)
    J2 = np.diag(J2sign)
    A2 = J2 - T.T @ J2 @ T
    evA2 = np.linalg.eigvalsh((A2 + A2.T) / 2)
    print(f"  分位阈值 J: +1 占比 {float((J2sign>0).mean()):.4f}, "
          f"A2 最小本征值 = {evA2.min():.5f}")

    # 参考：ρ(T~) 直接对角化
    rho = max(abs(z) for z in evals)
    print(f"  ρ(T~) = {rho:.4f} (参考)")

    res = {"c": c, "M": M, "rho": float(rho),
           "Jsign_pos_frac": float((Jsign > 0).mean()),
           "min_ev_A": float(min_ev),
           "min_ev_A2": float(evA2.min())}
    p = out_path("finiten", "census_krein.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("->", p)


if __name__ == "__main__":
    main()
