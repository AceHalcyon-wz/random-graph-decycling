# -*- coding: utf-8 -*-
"""
Finite-size scaling of the adaptive multi-round decycling algorithm, with the
fractional terminal step, against the analytic (n -> infinity) prediction
u_multi(c) from decycling.mathcore.multi_round.

If the simulated cost converges DOWN to u_multi(c) as n grows, the analytic
hydrodynamic prediction is confirmed and can be used as a theorem constant.

CLI 封装: 实现在 decycling.experiments.
用法:  python scaling_multiround.py [n1,n2,...]
"""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import sys

from decycling import experiments


def main():
    ns = ([int(x) for x in sys.argv[1].split(",")]
          if len(sys.argv) > 1 else [30000, 120000, 480000])
    experiments.scaling_study(ns=ns)


if __name__ == "__main__":
    main()
