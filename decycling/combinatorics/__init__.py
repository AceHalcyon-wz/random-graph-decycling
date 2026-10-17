# -*- coding: utf-8 -*-
"""combinatorics — 组合计数与生成函数层（严格下界的数学机器）。

egf          定理 B 的森林计数指数生成函数 (对数域精确递推)
forestcount  f_{k,j} = k![u^k]T(u)^t/t! 的精确对数域 DP (定理 F 的
             独立验证路径; solve 归档脚本均已改为转发此实现)
condmoment   定理 F (条件化一阶矩, 第 12-13 轮): 森林生成函数双参数率
             函数 fk(a,l) (凝聚/非凝聚双分支闭式) 与 Legendre 逆 phihat;
             G(n,p) 退火率 g_p 与 G(n,m) 条件化率 g_m; 下界 1-alpha_m
degcond      定理 G (度序列条件化一阶矩, 第 14-15 轮): 度加权块 EGF 闭式
             恒等式 (Cayley T=R-R^2/2 的多类型推广), 尘埃鞍点显式解,
             巨树支, 配对率 r_R, 组装变分 g_d -> 下界 1-alpha_d;
             c>=3 全域支配一切下界 (窗口 1.078-1.102)
secondmoment 诱导森林二阶矩 (第 11 轮): 加权森林求值器 W 的多变量
             (z,y)-EGF (禁核-核边, 暴力枚举钉死), 缩减恒等式 B_j,k,
             退火-退火率 R0 与失效边界 alpha_2m0
quenchmoment 淬火二阶矩精确机器 (第 15 轮, F2 重启): 双集残差匹配 R2,
             双森林求和 P_both, 按重叠分层 E[X^2]; Prufer 枚举限 n≲10,
             用作公式钉死与未来解析式的有限 n 仲裁器
"""
from . import egf  # noqa: F401
from . import forestcount  # noqa: F401
from . import condmoment  # noqa: F401
from . import degcond  # noqa: F401
from . import secondmoment  # noqa: F401
from . import quenchmoment  # noqa: F401
