# -*- coding: utf-8 -*-
"""
Continuous-fluid deletion upper bound (Theorem D**) on the decycling number.

Delete, at each infinitesimal step, a vertex of *currently* maximum core
degree and re-peel for free.  The deletion set is therefore defined
adaptively,

    D = {d_0 >= J_0} u {d_1 >= J_1} u ...      (d_i = degree in the i-th
                                                surviving core)

rather than by a single threshold on the original core degree.  In the fluid
limit the state (core degree profile mu_k) obeys

    d mu_k / dt = -1[k=J] - (J / (S (1-beta))) * (k mu_k - (k+1) mu_{k+1})
    dM / dt     = -(1 + J beta / (1 - beta))

with S = sum k mu_k, M = sum mu_k, beta = 2 mu_2 / S.  Each deleted vertex
removes 1 + J beta/(1-beta) vertices of core mass (1 directly plus the
peeling cascade), an efficiency monotone in J, so deleting the current
maximum core degree is optimal within degree-based local rules.

CLI 封装: 全部实现在 decycling.mathcore (u_fluid / u_fluid_extrap)
         与 decycling.tables (fluid_table).
用法:  python fluid_bound.py [--cs 1.5,3,8] [--fast]
"""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import argparse
import json
import os
import sys

from decycling import tables
from decycling.paths import out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cs", default=None,
                    help="comma-separated c values (default: 内置表)")
    ap.add_argument("--fast", action="store_true",
                    help="用较粗的相对步长 (2e-3/1e-3), 快 ~10 倍, 精度 ~1e-4")
    a = ap.parse_args()
    cs = None if a.cs is None else [float(x) for x in a.cs.split(",")]
    rels = (2e-3, 1e-3) if a.fast else (2e-4, 1e-4)
    rows = tables.fluid_table(cs=cs, rels=rels)
    path = out("analytic", "fluid_bound.json")
    with open(path, "w") as fh:
        json.dump(rows, fh, indent=2)
    print("\nwritten ->", path)


if __name__ == "__main__":
    sys.exit(main())
