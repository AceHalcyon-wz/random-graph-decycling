# -*- coding: utf-8 -*-
"""
Falsification test for the new degree-threshold upper bound.

Two experiments on explicit Erdos-Renyi graphs:

 (A) ONE-SHOT.  Delete every vertex of G-degree >= J (plus a fraction theta of
     degree J) with (J, theta) taken from the analytic prediction, then peel.
     Prediction: the 2-core of the survivor is O(1) (subcritical), so the
     deleted set plus o(n) extra vertices is a decycling set.

 (B) MULTI-ROUND.  Run the actual adaptive algorithm: repeatedly delete all
     vertices of CURRENT core degree >= J for J = Jmax, Jmax-1, ..., peel for
     free, stop when the core dies.  The output is a *certificate* (verified
     acyclic).  Compare its size with the analytic prediction u_multi(c).

CLI 封装: 实现在 decycling.experiments.
用法:  python verify_upper_bound.py [n]
"""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import sys

from decycling import experiments


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    experiments.upper_bound_sweep(n=n)


if __name__ == "__main__":
    main()
