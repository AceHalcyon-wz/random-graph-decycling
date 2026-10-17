# -*- coding: utf-8 -*-
"""numerics — 数值验证、实验与可视化层。

theoremB    定理 B 常数的一阶矩验证 (V1 暴力校验 / V2 Cauchy / V3 外推 /
            V4 数值零点 / V5 解析前提)
theoremE    定理 E (伪森林松弛渐近免费) 的一阶矩验证: 伪森林与森林的
            指数率同率 (V1 暴力 / V2 (1/4)ln k/n 衰减 / V3 同趋于 g /
            V4 伪森林指数 >= 森林指数)
tables      解析常数表 (定理 A/B/C/D/D* 与新界的对照)
experiments 有限 n 实验: SA 管线、判据检验、有限尺寸标度、无剥叶变体
plots       汇总图与缝隙图
"""
from . import theoremB  # noqa: F401
from . import theoremE  # noqa: F401
from . import tables  # noqa: F401
from . import experiments  # noqa: F401
from . import plots  # noqa: F401
