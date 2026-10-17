# -*- coding: utf-8 -*-
"""statphys — 统计物理层（空腔法与基态采样）。

cavity  空腔法 (a1): Zhou-2013 伪森林模型的有限 beta BP 种群动力学
        (bp_popdyn) / min-sum (beta->inf) / 能量型 SP(y) /
        popdyn_rs (RS 支唯一正确口径, 第 16 轮审计确立, 第 17 轮下沉:
        分布级阻尼 + 周期-2 环探测 + 自适应加阻尼) /
        实例 loopy BP (instance_bp_*, 第 9 轮槽位定向修正版,
        树精确性 <1e-10 经自检钉死) / 小图暴力枚举验证;
        RR 相图 beta_d(K) 已定量复现论文 (K=16: 3.6507 vs 3.64)。
        注意: 第 8/9 轮的逐指标混合阻尼为 bug (种群塌缩为点质量),
        其 theta_RS 与 beta_d 数值全部作废, 以第 16/17 轮重测为准
sa      贪心 + 硬约束模拟退火基态采样 (并查集森林不变式; 证书一律经
        独立并查集无圈性验证)
"""
from . import cavity  # noqa: F401
from . import sa  # noqa: F401
