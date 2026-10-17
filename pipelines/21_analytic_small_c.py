# -*- coding: utf-8 -*-
"""
Small-c comparison of every constant:
  Psi(c)          Theorem A (2-core excess-degree accumulation)
  1-alpha*(c)     Theorem B (first moment / annealed)
  r(c)            Prop. C (spanning-forest endpoint argument)
  u_1(c)          Theorem D (one-shot degree-threshold deletion)
  u_*(c)          Theorem D* (iterated deletion with free re-peeling)
  u_new(c)        kernel construction: delete core-degree >= 4, then the
                  maximal-induced-tree lemma (FVS <= (n + 2 kappa)/3) on the
                  suppressed subcubic remainder

All constants are per original n.

CLI 封装: 实现在 decycling.tables.
用法:  python new_bound_check.py
"""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

from decycling import tables


def main():
    tables.small_c_table()


if __name__ == "__main__":
    main()
