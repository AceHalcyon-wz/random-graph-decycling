# -*- coding: utf-8 -*-
"""R593 theta K_{2,q} 重构敏感度 K_theta(q, alpha) 的闭式 + 饱和定理 + 抑制因子。

对象：theta K_{2,q}（2 hub u,v + q spoke，每 spoke 连 u,v；含 C(q,2) 个 4-环，
全部共享 u,v）。在二拷贝 planted 模型上算：
  Z(alpha, nu) = E[ 1[S 森林] * 1[T 森林] ]，
  K_theta := (d/d eps)[ E[X^2]/E[X]^2 ]_{eps=0}, eps = nu - alpha^2（重构重叠超额）。
闭式（本脚本推导，见 docstring 底部）：
  f = 1 - (1-a)^q - q a (1-a)^{q-1}            # P(>=2 spoke in S)
  p = 1 - a^2 f                                # P(S 森林)
  g(nu) = E[B_S B_T] = 2f - 1 + d^{q-1}(d + 2q b + q a),  a=nu,b=a-nu,d=1-2a+nu
  K = [ 2 a^2 f^2 + a^4 g'(a^2) ] / p^2,  g'(a^2) = (q-1)(1-a)^{2q-4}[ (1-a)^2+2q a(1-a)+q a^2 ] - (q-1)(1-a)^{2q-2}
饱和定理（q -> inf, a 固定）：
  f -> 1, g'(a^2) -> 0, p -> 1-a^2  ==>  K_theta -> 2 a^2 / (1-a^2)^2  (有界!)
  而 naive 独立环求和 = C(q,2) * K_single = C(q,2) * 4 a^6/(1-a^4)^2 -> inf。
  ==> 抑制因子 naive/K_theta -> inf（重叠抑制的定量饱和形态）。

验证：与 R591 实测（alpha=2/3: 0.545/1.349/2.03/2.48）逐位比对 + 4-state 蛮力枚举
交叉验证（独立路径，D-16 纪律）。
用法: python research/finiten/theta_sensitivity.py
"""
import json, sys
import numpy as np
from math import comb, factorial
from itertools import product
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path


def K_theta_closed(alpha, q):
    """闭式（解析推导，含 (1,1) 交叉项 b^2——初版漏此项被蛮力验证抓出）。

    g(nu) = E[B_S B_T] = 2f - 1 + d^{q-2} * h,  h = d^2 + 2q b d + q(q-1) b^2 + q a d
    h' = (2-q)d + (4q-2q^2)b + q a
    g'(nu) = (q-2) d^{q-3} h + d^{q-2} h'
    """
    a = alpha
    if q < 1:
        return 0.0
    f = 1.0 - (1.0 - a) ** q - q * a * (1.0 - a) ** (q - 1)
    p = 1.0 - a * a * f
    # g'(a^2): d=(1-a)^2, b=a(1-a), a2=a^2
    d0 = (1.0 - a) ** 2
    b0 = a * (1.0 - a)
    a0 = a * a
    h = d0 * d0 + 2.0 * q * b0 * d0 + q * (q - 1) * b0 * b0 + q * a0 * d0
    hp = (2.0 - q) * d0 + (4.0 * q - 2.0 * q * q) * b0 + q * a0
    if q == 2:
        gp = hp  # d^{q-2}=d^0=1, (q-2)d^{q-3}=0
    else:
        gp = (q - 2) * d0 ** (q - 3) * h + d0 ** (q - 2) * hp
    K = (2.0 * a * a * f * f + a ** 4 * gp) / (p * p)
    return K


def K_theta_brute(alpha, q, eps=1e-6):
    """4-state 蛮力枚举 + 有限差分（独立验证）。"""
    a = alpha
    # 每顶点 4 态: 0=(0,0) 1=(1,0) 2=(0,1) 3=(1,1)   (S,T 成员)
    def Z(nu):
        aa = nu; b = a - nu; d = 1.0 - 2.0 * a + nu
        w = {0: d, 1: b, 2: b, 3: aa}
        # u,v 态 + q spoke 态。指示器: S 森林 = NOT(u,v in S 且 >=2 spoke in S)
        # 直接枚举 u,v 的 4 态（16 组合）+ spoke 的 multinomial 计数
        tot = 0.0
        # spoke 计数: N11(both) N10(S only) N01(T only) N00(none)
        for su in range(4):
            for sv in range(4):
                uS = (su in (1, 3)); uT = (su in (2, 3))
                vS = (sv in (1, 3)); vT = (sv in (2, 3))
                wuv = w[su] * w[sv]
                # 枚举 spoke 计数 (N11,N10,N01) 满足 N11+N10+N01<=q
                for N11 in range(q + 1):
                    for N10 in range(q - N11 + 1):
                        for N01 in range(q - N11 - N10 + 1):
                            N00 = q - N11 - N10 - N01
                            # spoke 权重
                            nf = factorial(q) / (factorial(N11) * factorial(N10) *
                                                factorial(N01) * factorial(N00))
                            wgt = wuv * nf * (aa ** N11) * (b ** (N10 + N01)) * (d ** N00)
                            # S 森林: NOT(u in S, v in S, N11+N10 >= 2)
                            Sfor = not (uS and vS and (N11 + N10 >= 2))
                            Tfor = not (uT and vT and (N11 + N01 >= 2))
                            if Sfor and Tfor:
                                tot += wgt
        return tot

    Z0 = Z(a * a)
    Z1 = Z(a * a + eps)
    # E[X^2]/E[X]^2 = Z / p^2, p = P(S 森林) = sqrt(Z(a^2))
    p2 = Z0  # = p^2（独立拷贝）
    K = (Z1 - Z0) / eps / p2
    return K


def K_single(alpha):
    return 4.0 * alpha ** 6 / (1.0 - alpha ** 4) ** 2


def main():
    res = {"alpha": [], "q": [], "K_closed": [], "K_brute": [],
           "naive": [], "suppression": []}
    print("=== 验证 R591: alpha=2/3, q=2..5 ===")
    for q in (2, 3, 4, 5):
        kc = K_theta_closed(2.0 / 3.0, q)
        kb = K_theta_brute(2.0 / 3.0, q)
        naive = comb(q, 2) * K_single(2.0 / 3.0)
        print(f"  q={q}: K_closed={kc:.5f}  K_brute={kb:.5f}  naive={naive:.4f}  "
              f"suppression(naive/K)={naive/kc:.4f}  K/naive={kc/naive:.4f}")
    print()
    print("=== 饱和扫描: K_theta(q) vs q, alpha 固定 ===")
    for alpha in (2.0 / 3.0, 0.75, 0.5):
        sat = 2.0 * alpha * alpha / (1.0 - alpha * alpha) ** 2
        row = [f"alpha={alpha:.3f} sat={sat:.4f}:"]
        for q in (2, 3, 4, 5, 8, 12, 20):
            row.append(f"q{q}={K_theta_closed(alpha, q):.4f}")
        print("  " + " ".join(row))
    print()
    print("=== 抑制因子 naive/K_theta 的 alpha 依赖 (q=3) ===")
    for alpha in (0.5, 0.6, 2.0 / 3.0, 0.7, 0.75, 0.8):
        k = K_theta_closed(alpha, 3)
        naive = comb(3, 2) * K_single(alpha)
        print(f"  alpha={alpha:.4f}: K={k:.4f} naive={naive:.4f} "
              f"suppression={naive/k:.4f} (R591 口径 K/naive={k/naive:.4f})")

    # 落盘
    for alpha in (2.0 / 3.0, 0.75):
        for q in (2, 3, 4, 5, 8, 12, 20):
            res["alpha"].append(alpha)
            res["q"].append(q)
            kc = K_theta_closed(alpha, q)
            res["K_closed"].append(kc)
            res["K_brute"].append(K_theta_brute(alpha, q) if q <= 5 else None)
            res["naive"].append(comb(q, 2) * K_single(alpha))
            res["suppression"].append((comb(q, 2) * K_single(alpha)) / kc)
    p = out_path("finiten", "theta_sensitivity.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1)
    print("\n->", p)


if __name__ == "__main__":
    main()
