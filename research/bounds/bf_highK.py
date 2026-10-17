"""R427/R428：d=5,6,7 一阶矩下界 b(d) 的高 K 精化（K≤2400，双模型外推）。

目标：分辨 R406（K=60–400）的 b(d) 表在 d≥5 处是否有小 K 外推偏置；
d=3/4 边界钉死精确（1/4、1/3）作校准。输出 decycling_results/firstmoment/bf_highK.json。
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from decycling.paths import out                                     # noqa: E402
from research.bounds.pseudoforest_firstmoment import (              # noqa: E402
    npf_log_table, threshold)


def run(ds=(5, 6, 7), Ks=(400, 600, 900, 1300, 1800, 2400)):
    rows = []
    for d in ds:
        for K in Ks:
            t0 = time.time()
            Nlog = npf_log_table(d, K, forest_only=True)
            a = threshold(d, Nlog, K)
            rows.append(dict(d=d, K=K, alpha=float(a), b=1 - float(a),
                             secs=round(time.time() - t0, 1)))
            print(f"d={d} K={K}: 1-alpha={1-a:.7f} ({time.time()-t0:.0f}s)",
                  flush=True)
        sub = [r for r in rows if r["d"] == d]
        Ksv = np.array([r["K"] for r in sub], float)
        v = np.array([r["alpha"] for r in sub], float)
        for name, X in [
            ("A(lnK/K+1/K)", np.column_stack([np.ones_like(Ksv),
                                              np.log(Ksv) / Ksv, 1 / Ksv])),
            ("B(lnK/K)", np.column_stack([np.ones_like(Ksv),
                                          np.log(Ksv) / Ksv]))]:
            c, *_ = np.linalg.lstsq(X, v, rcond=None)
            print(f"  d={d} {name}: 1-alpha_inf={1-c[0]:.7f} "
                  f"resid={np.max(np.abs(X @ c - v)):.1e}", flush=True)
    path = out("firstmoment", "bf_highK.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1)
    print("saved", path)
    return rows, path


if __name__ == "__main__":
    run()
