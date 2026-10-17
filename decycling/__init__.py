# -*- coding: utf-8 -*-
"""
decycling — 随机图去环数 (最小反馈顶点集) 项目的核心库.

本包是全部解析常数与图算法的唯一实现来源 (single source of truth);
pipelines/ 下的阶段脚本均为调用本包的薄封装 (CLI).

学科子包结构 (2026-09-02 架构革新: 由扁平模块表重组为学科分层):
  paths        输出目录等路径约定 (顶层, 全包共用)
  graphthy     图论与随机图结构: graphs (采样/CSR/剥叶/证书),
               mathcore (2-核不动点, Psi, alpha*, r, 定理 D/D*, 流体 u_inf)
  combinatorics 组合计数与生成函数: egf (森林 EGF), forestcount (精确 DP),
               condmoment (定理 F, m 条件化), degcond (定理 G, 度条件化),
               secondmoment (退火二阶矩 W), quenchmoment (淬火二阶矩 R2)
  statphys     统计物理: cavity (BP/min-sum/SP(y)/popdyn_rs/实例 BP),
               sa (模拟退火基态证书)
  numerics     数值验证与实验: theoremB, theoremE, tables, experiments,
               plots

向后兼容: 本子包化移动保持了两种旧式导入 ——
  from decycling import mathcore      (属性式, 经下方再导出)
  from decycling.mathcore import X    (子模块路径式, 经 sys.modules 别名)
全部既有 pipelines/、tests/、research/ 脚本无需修改即可运行。

注意: 高精度 (mpmath) 认证版常数在 pipelines/40_certify_mpmath.py 中
独立维护, 刻意不并入本包, 以保持认证管线与双精度管线的完全独立.

分层: pipelines/ (数值计算) 只允许依赖 decycling/ (建模求解), 不得反向依赖
research/ (探索留档). research/ 中的迭代脚本可依赖 decycling/ 并保留历史推导
记录.
"""

__version__ = "3.0"

from . import paths  # noqa: F401  (确保 OUTDIR 在导入包时即就绪)

from .graphthy import graphs, mathcore  # noqa: F401
from .combinatorics import (egf, forestcount, condmoment, degcond,  # noqa: F401
                            secondmoment, quenchmoment)  # noqa: F401
from .statphys import cavity, sa  # noqa: F401
from .numerics import theoremB, theoremE, tables, experiments, plots  # noqa: F401

# --- 子模块路径式导入的兼容别名 (decycling.X == decycling.<子包>.X) ---
import sys as _sys

for _m in (graphs, mathcore, egf, forestcount, condmoment, degcond,
           secondmoment, quenchmoment, cavity, sa, theoremB, theoremE,
           tables, experiments, plots):
    _sys.modules[f"{__name__}.{_m.__name__.rsplit('.', 1)[-1]}"] = _m
del _sys, _m
