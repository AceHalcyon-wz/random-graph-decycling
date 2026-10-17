# -*- coding: utf-8 -*-
"""
定理 B (一阶矩/退火下界) 的数值判定: E[# induced forests of size k] 的精确
计算与指数外推. 检查项 V1-V5 见 decycling.theoremB 模块 docstring.

CLI 封装: 实现在 decycling.theoremB.
用法:  python verify_theoremB.py
"""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

from decycling import theoremB


def main():
    theoremB.run()


if __name__ == "__main__":
    main()
