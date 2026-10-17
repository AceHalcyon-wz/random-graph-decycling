# -*- coding: utf-8 -*-
"""R595 一般环簇的重构敏感度 K_H 通用计算 + 「分支顶点计数」猜想验证。

对任意小图 H（环簇 = 连通圈并），算二拷贝 planted 模型的重构敏感度
  K_H = (d/d eps)[ E[X^2]/E[X]^2 ]_{eps=0}, eps = nu - alpha^2。
方法：森林对剖面 N[s][t][o] = #{ (S,T): S,T 皆森林, |S|=s, |T|=t, |S∩T|=o }，
  Z(alpha,nu) = sum N[s][t][o] nu^o (alpha-nu)^{s+t-2o} (1-2alpha+nu)^{n-s-t+o}，
  K_H = (1/p^2) dZ/dnu |_{nu=alpha^2}, p = P(S 森林) = sum_k X_k alpha^k(1-alpha)^{n-k}。
精确 Fraction 算术（小图），验证：
  (a) 与 theta_sensitivity.py 的 K_theta 闭式逐位一致（sanity）；
  (b) 分支顶点计数猜想 K_H <= |B| * alpha^2/(1-alpha^2)^2（theta |B|=2 饱和 = 2*1.44=2.88）。
用法: python research/finiten/cluster_sensitivity.py
"""
import sys
from fractions import Fraction
from math import comb
from itertools import combinations
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path


def is_forest(V, edges, S):
    """S ⊆ V 诱导子图是否森林（|E(S)| = |S| - c(S)）。"""
    Sset = set(S)
    ecount = sum(1 for (u, v) in edges if u in Sset and v in Sset)
    if ecount == 0:
        return True
    # union-find 数分量
    parent = {x: x for x in S}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for (u, v) in edges:
        if u in Sset and v in Sset:
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
    comps = len({find(x) for x in S})
    return ecount == len(S) - comps


def K_H(vertices, edges, alpha=Fraction(2, 3), verbose=True):
    n = len(vertices)
    V = range(n)
    # 森林多项式 X[s]
    forest_by_mask = {}
    X = {}
    for mask in range(1 << n):
        S = [i for i in range(n) if (mask >> i) & 1]
        if is_forest(V, edges, S):
            forest_by_mask[mask] = True
            s = len(S)
            X[s] = X.get(s, 0) + 1
    # 森林对剖面 N[s][t][o]
    masks = list(forest_by_mask.keys())
    N = {}
    for m1 in masks:
        S1 = [i for i in range(n) if (m1 >> i) & 1]
        s = len(S1)
        for m2 in masks:
            T = [i for i in range(n) if (m2 >> i) & 1]
            t = len(T)
            o = (m1 & m2).bit_count()
            N[(s, t, o)] = N.get((s, t, o), 0) + 1
    # p(alpha)
    p = sum(Fraction(X.get(k, 0)) * (alpha ** k) * ((1 - alpha) ** (n - k))
            for k in X)
    # dZ/dnu at nu=alpha^2
    dZ = Fraction(0)
    a2 = alpha * alpha
    for (s, t, o), cnt in N.items():
        A = s + t - 2 * o
        B = n - s - t + o
        # term = nu^o (alpha-nu)^A (1-2alpha+nu)^B ; d/ dnu at nu=a2
        nu = a2
        t1 = o * (nu ** (o - 1)) * ((alpha - nu) ** A) * ((1 - 2 * alpha + nu) ** B) if o >= 1 else 0
        t2 = (nu ** o) * A * ((alpha - nu) ** (A - 1)) * (-1) * ((1 - 2 * alpha + nu) ** B) if A >= 1 else 0
        t3 = (nu ** o) * ((alpha - nu) ** A) * B * ((1 - 2 * alpha + nu) ** (B - 1)) if B >= 1 else 0
        dZ += cnt * (t1 + t2 + t3)
    K = dZ / (p * p)
    # 分支顶点
    deg = [0] * n
    for (u, v) in edges:
        deg[u] += 1
        deg[v] += 1
    Bcnt = sum(1 for d in deg if d >= 3)
    if verbose:
        print(f"  n={n} m={len(edges)} |B|={Bcnt}  K_H={float(K):.5f}  "
              f"bound(|B|*a2/(1-a2)^2)={Bcnt * float(a2/(1-a2)**2):.5f}  "
              f"K<=bound? {K <= Bcnt * a2/(1-a2)**2}")
    return K, Bcnt


def theta(q):
    """K_{2,q}: hub 0,1; spokes 2..q+1."""
    verts = list(range(q + 2))
    edges = []
    for i in range(q):
        edges.append((0, 2 + i))
        edges.append((1, 2 + i))
    return verts, edges


def triangle_theta():
    """3 分支顶点 a=0,b=1,c=2；每边 2 条长度-2 内部不交路。"""
    verts = list(range(9))
    edges = [(0, 3), (3, 1), (0, 4), (4, 1),   # ab side
             (1, 5), (5, 2), (1, 6), (6, 2),   # bc side
             (2, 7), (7, 0), (2, 8), (8, 0)]   # ca side
    return verts, edges


def square_theta():
    """4 分支顶点 a,b,c,d 成环；每相邻对 2 条长度-2 路。n=12。"""
    verts = list(range(12))
    # 分支 0,1,2,3; 度-2 顶点 4..11（每边 2 个）
    edges = [(0, 4), (4, 1), (0, 5), (5, 1),   # 0-1
             (1, 6), (6, 2), (1, 7), (7, 2),   # 1-2
             (2, 8), (8, 3), (2, 9), (9, 3),   # 2-3
             (3, 10), (10, 0), (3, 11), (11, 0)]  # 3-0
    return verts, edges


def main():
    a = Fraction(2, 3)
    print(f"alpha = 2/3, per-branch bound alpha^2/(1-alpha^2)^2 = "
          f"{float(a*a/(1-a*a)**2):.5f}")
    print("=== sanity: theta K_{2,q} 闭式复现 ===")
    for q in (2, 3, 4):
        K, B = K_H(*theta(q), alpha=a)
    print("=== 3 分支顶点 cluster (triangle theta) ===")
    K3, B3 = K_H(*triangle_theta(), alpha=a)
    print("=== 4 分支顶点 cluster (square theta) ===")
    K4, B4 = K_H(*square_theta(), alpha=a)
    print()
    print(f"结论: |B|=2 theta 饱和 2*1.44=2.88; |B|=3 实测 {float(K3):.5f} "
          f"(<=3*1.44=4.32? {K3 <= 3*a*a/(1-a*a)**2}); "
          f"|B|=4 实测 {float(K4):.5f} (<=4*1.44=5.76? {K4 <= 4*a*a/(1-a*a)**2})")


if __name__ == "__main__":
    main()
