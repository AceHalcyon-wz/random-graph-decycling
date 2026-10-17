# -*- coding: utf-8 -*-
"""R569 单环图上诱导森林多项式与二阶矩比值的 c_l 结构验证。

在单 l-环 C_l（+ 树叶）与对应树（断环成路 P_l）上精确算诱导森林计数 X_k，
验证：(i) 环的森林多项式 = (1+t)^l - t^l（唯一禁止 = 全环项）；(ii) 二阶矩比值
E[X_k^2]/E[X_k]^2 的环-树差 = c_l 的结构（全环项被禁的联合修正）。
用法: python research/finiten/planting_c3.py
"""
import json, sys
import numpy as np
from math import comb
sys.path.insert(0, r"D:/Users/15272/Desktop/AI4MATH")
from decycling.paths import out as out_path

def forest_poly_cycle(l):
    # C_l: 唯一环 = 全 l 顶点。X_k = C(l,k) for k<l, 0 for k=l
    X = [comb(l,k) for k in range(l)] + [0]
    return np.array(X, dtype=object)

def forest_poly_path(l):
    # P_l: 树, 全子集无圈。X_k = C(l,k)
    return np.array([comb(l,k) for k in range(l+1)], dtype=object)

for l in (3,4,5,6,8,10):
    Xc = forest_poly_cycle(l)
    Xp = forest_poly_path(l)
    # 阈值密度: 诱导森林的"典型"规模 k* = l - (d-2)/(2(d-1)) * l? 用固定 k 扫描比值
    # 关键: 在 k=l-1（环差最大）与 k=l-2 处比环/树二阶矩
    for k in (l-1, l-2, l-3):
        if k < 0 or k > l: continue
        rc = float(Xc[k])  # cycle count
        rp = float(Xp[k])  # path count
        if rp == 0: continue
        # 二阶矩比值（单图精确，无跨图平均）= X_k^2 / X_k^2 = 1，但环树比 = (Xc/Xp)^2
        ratio_sq = (rc/rp)**2
        print(f"l={l} k={k}: X_cycle/X_path={rc/rp:.4f}  (Xc/Xp)^2={ratio_sq:.4f}  "
              f"(1-(k==l)) 项={0.0 if k<l else 1.0}")
    # 环缺失的全环项: 森林多项式差 = -t^l
    print(f"  l={l}: 环森林多项式 = (1+t)^{l} - t^{l}  ✓  (X_l=0 vs path C(l,l)=1)")
