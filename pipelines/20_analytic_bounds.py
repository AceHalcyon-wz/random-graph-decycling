# -*- coding: utf-8 -*-
"""
New upper bound on the decycling number of G(n,c/n):

  Delete every vertex of degree >= J (plus a fraction of degree-J), then the
  surviving graph has bounded max degree and mean excess degree
        nu = sum_{v in W} d_v(d_v-1) / (2m).
  If nu < 1 the 2-core of the survivor vanishes, so the survivor is a forest
  plus o(n) unicyclic components.

CLI 封装: 全部实现在 decycling.mathcore / decycling.tables.
用法:  python upper_bound_v2.py
"""

# --- 项目根路径引导 (本脚本位于 pipelines/, 需把项目根加入 sys.path) ---
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))

import json
import os
import sys

from decycling import tables
from decycling.paths import out


def main():
    rows = tables.upper_bound_table()
    path = out("analytic", "upper_bound_v2.json")
    with open(path, "w") as fh:
        json.dump(rows, fh, indent=2)
    print("\nwritten ->", path)


if __name__ == "__main__":
    sys.exit(main())
