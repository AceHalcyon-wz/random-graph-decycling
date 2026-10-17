# -*- coding: utf-8 -*-
"""
Run the NO-PEEL iterated deletion on explicit Erdos-Renyi graphs.

Algorithm: while nu(current graph) >= 1, delete every vertex whose CURRENT
degree (in the surviving graph) exceeds J, for J = current max degree,
max-1, ...  No 2-core / peeling step in between.  Output is a certificate
(verified acyclic by an independent union-find check).

Difference from the peeling variant (Theorem D*): there, after each deletion
one takes the 2-core of the survivor, and the fact that this 2-core is again a
configuration model is exactly the heavy standard input (F2').  Here no
intermediate 2-core is taken: each round only deletes the currently-highest
degree class, so the degree profile of the survivor is a plain binomial
thinning of the previous one, controllable by linearity + Azuma (the tools
already proved in Theorem D).  All peeling is deferred to the final step,
where it is absorbed by the subcriticality criterion together with (F4).

CLI 封装: 实现在 decycling.experiments / decycling.tables.
用法:
    python verify_nopeel.py [n1,n2,...]     有限 n 实验 (默认 60000)
    python verify_nopeel.py --analytic      解析常数对照表 (并入原
                                            multiroud_nopeel.py 的输出)
"""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import sys

from decycling import experiments, tables


def main():
    if "--analytic" in sys.argv:
        tables.nopeel_table()
        return
    ns = ([int(x) for x in sys.argv[1].split(",")]
          if len(sys.argv) > 1 and not sys.argv[1].startswith("-")
          else [60000])
    experiments.nopeel_experiment(ns=ns)


if __name__ == "__main__":
    main()
