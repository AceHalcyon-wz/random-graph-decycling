# -*- coding: utf-8 -*-
"""缝隙图: 新旧双侧界 (左) 与窗口相对宽度 u/ell (右).

SA 证书点与 n=6e4 迭代算法点从 decycling_results/ 下的既有 JSON 读取,
不再硬编码. CLI 封装: 实现在 decycling.plots.
用法:  python plot_gap.py
"""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

from decycling import plots


def main():
    print("written ->", plots.gap_figure())


if __name__ == "__main__":
    main()
