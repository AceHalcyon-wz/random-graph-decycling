# -*- coding: utf-8 -*-
"""
随机图去环数 (minimum feedback vertex set / decycling number) 主数值管线.

产出:
  1) G(n,c/n) 与随机 d-正则图上 phi(G)/n 的模拟退火 (SA) 基态数值
  2) 2-核超额度-度数下界 (定理 A) 的经验值 (n=10^6) 与解析值
  3) 一阶矩/退火下界 (定理 B) 的解析常数 alpha*(c)
  4) 平凡上界 (命题 C): (c-2)/2 + q(c)
  5) 校准: 随机三正则图 phi/n -> 1/4 (已知定理)

协议: 未使用任何外部文献数值; 全部常数由本项目脚本自算.

CLI 封装: 实现在 decycling.experiments / decycling.plots.
用法:
    python decycling_main.py           快速模式 (校准点, 约 1 分钟)
    python decycling_main.py --full    完整模式 (18 个 SA 点, 约 15 分钟)
"""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import sys

from decycling import experiments


def main():
    experiments.sa_pipeline(full="--full" in sys.argv)


if __name__ == "__main__":
    main()
