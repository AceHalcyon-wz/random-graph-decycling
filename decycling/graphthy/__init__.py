# -*- coding: utf-8 -*-
"""graphthy — 图论与随机图结构层。

graphs    显式图上的采样 (ER / 配置模型 / 双边交换 MCMC), CSR,
          剥叶 (2-核), 无圈性验证, 有限 n 删除算法 (产证书)
mathcore  双精度解析常数: 2-核不动点 (rho, 核剖面), Psi(c), alpha*(c),
          r(c), 度阈值删除 (定理 D / D*), 无剥叶变体, 小 c 核构造界,
          流体上界 u_infty (核度分布 ODE)
"""
from . import graphs  # noqa: F401
from . import mathcore  # noqa: F401
