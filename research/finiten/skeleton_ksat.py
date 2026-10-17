# -*- coding: utf-8 -*-
"""R598 骨架独立集敏感度 K_sat(G) 的闭式推导与精确验证。

背景（R595/R596）：一般环簇 H 的重构敏感度 K_H ≤ K_sat(skel(H))，其中
skel(H) = 收缩度-2 路径得的骨架（多重图，顶点 = 分支顶点 deg≥3），
K_sat(G) = 骨架 G 的「独立集敏感度」——模型 =「forest ⟺ S 在 G 中独立」。

本脚本推导并验证 K_sat(G) 的闭式：

  定理 R598-A（K_sat 闭式）：
    K_sat(G) = Σ_{v∈V} [ (α − q_v) / (α(1−α)) ]² ，
    其中 q_v = P(v ∈ S | S 是 G 的独立集) 为单拷贝硬核（独立集）模型的边际占有。

推导链（三行，纯代数）：
  (1) 二拷贝 planted 模型在 ν=α² 处：状态 σ_v ∈ {00,01,10,11}，权重
      w_00=(1−α)², w_01=w_10=α(1−α), w_11=α²；
      K_sat = (1/Z) ∂Z/∂ν = Σ_v E[ g(σ_v) | 有效 ]，g=∂ln w/∂ν|_{ν=α²}：
      g(00)=1/(1−α)², g(01)=g(10)=−1/(α(1−α)), g(11)=1/α²。
  (2) 关键因式分解：g(σ_v) = h(x_v)·h(y_v)，x_v=1[v∈S], y_v=1[v∈T]，
      h(0)=1/(1−α), h(1)=−1/α（逐状态验证）。
      ⟹ E[g(σ_v)1_valid] = E[h(x_v)1_Sindep]·E[h(y_v)1_Tindep] = (E[h(x_v)1_Sindep])²。
  (3) E[h(x_v)1_Sindep] = p·E[h(x_v)|indep] = p·[ (1−q_v)/(1−α) − q_v/α ]
      = p·(α−q_v)/(α(1−α))；除以 p² 得单顶点贡献 [(α−q_v)/(α(1−α))]²。

用法: python research/finiten/skeleton_ksat.py
"""
import sys
from fractions import Fraction
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path
import json


def independent_sets(V, edges):
    """枚举所有独立集（mask）。"""
    n = len(V)
    out_masks = []
    for mask in range(1 << n):
        ok = True
        for (u, v) in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                ok = False
                break
        if ok:
            out_masks.append(mask)
    return out_masks


def K_sat_brute(V, edges, alpha):
    """蛮力：独立集对剖面 ⟹ K_sat。"""
    n = len(V)
    masks = independent_sets(V, edges)
    X = {}
    for m in masks:
        s = m.bit_count()
        X[s] = X.get(s, 0) + 1
    p = sum(Fraction(X[k]) * alpha ** k * (1 - alpha) ** (n - k) for k in X)
    N = {}
    for m1 in masks:
        s = m1.bit_count()
        for m2 in masks:
            t = m2.bit_count()
            o = (m1 & m2).bit_count()
            N[(s, t, o)] = N.get((s, t, o), 0) + 1
    a2 = alpha * alpha
    dZ = Fraction(0)
    for (s, t, o), cnt in N.items():
        A = s + t - 2 * o
        B = n - s - t + o
        nu = a2
        term = Fraction(0)
        if o >= 1:
            term += o * nu ** (o - 1) * (alpha - nu) ** A * (1 - 2 * alpha + nu) ** B
        if A >= 1:
            term += nu ** o * A * (alpha - nu) ** (A - 1) * (-1) * (1 - 2 * alpha + nu) ** B
        if B >= 1:
            term += nu ** o * (alpha - nu) ** A * B * (1 - 2 * alpha + nu) ** (B - 1)
        dZ += cnt * term
    return dZ / (p * p)


def K_sat_closed(V, edges, alpha):
    """闭式 K_sat = Σ_v [(α−q_v)/(α(1−α))]²，q_v = 硬核边际。"""
    n = len(V)
    masks = independent_sets(V, edges)
    p = sum(Fraction(1) * alpha ** m.bit_count() * (1 - alpha) ** (n - m.bit_count())
            for m in masks)
    total = Fraction(0)
    for v in V:
        num = sum(Fraction(1) * alpha ** m.bit_count() * (1 - alpha) ** (n - m.bit_count())
                  for m in masks if (m >> v) & 1)
        qv = num / p
        term = (alpha - qv) / (alpha * (1 - alpha))
        total += term * term
    return total


def K2(): return list(range(2)), [(0, 1)]
def K3(): return list(range(3)), [(0, 1), (1, 2), (2, 0)]
def Kn(k):
    V = list(range(k))
    return V, [(i, j) for i in V for j in V if i < j]
def Cn(k):
    V = list(range(k))
    return V, [(i, (i + 1) % k) for i in V]
def Pn(k):
    V = list(range(k))
    return V, [(i, i + 1) for i in range(k - 1)]
def star(k):
    V = list(range(k + 1))
    return V, [(0, i) for i in range(1, k + 1)]


def main():
    alpha = Fraction(2, 3)
    graphs = {
        "K2": K2(), "K3": K3(), "K4": Kn(4), "K5": Kn(5), "K6": Kn(6),
        "C4": Cn(4), "C5": Cn(5), "C6": Cn(6),
        "P4": Pn(4), "P5": Pn(5), "P6": Pn(6),
        "star3": star(3),
    }
    results = {}
    print("alpha = 2/3")
    print(f"{'graph':8s} {'K_sat_brute':>12s} {'K_sat_closed':>13s} {'match':>6s}")
    all_match = True
    for name, (V, edges) in graphs.items():
        kb = K_sat_brute(V, edges, alpha)
        kc = K_sat_closed(V, edges, alpha)
        ok = (kb == kc)
        all_match &= ok
        results[name] = {"brute": float(kb), "closed": float(kc), "match": ok}
        print(f"{name:8s} {float(kb):12.5f} {float(kc):13.5f} {str(ok):>6s}")

    # 因子分解链的中间量验证（K_2 上）：E[h(x_v)1_indep] = p(α−q_v)/(α(1−α))
    print("\n=== 因子分解链中间量验证（K_2） ===")
    V, edges = K2()
    p = (1 - alpha) ** 2 + 2 * alpha * (1 - alpha)
    qv = alpha * (1 - alpha) / p
    lhs = (alpha - qv) / (alpha * (1 - alpha))
    print(f"  (alpha−q_v)/(alpha(1−alpha)) = {float(lhs):.6f} = "
          f"alpha/(1−alpha²) = {float(alpha/(1-alpha*alpha)):.6f}")
    print(f"\n{'全部闭式=蛮力逐位一致' if all_match else '存在失配!'}")

    out = out_path("finiten", "skeleton_ksat.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump({"alpha": float(alpha), "graphs": results,
                   "all_match": all_match}, f, ensure_ascii=False, indent=2)
    print(f"落盘 {out}")


if __name__ == "__main__":
    main()
