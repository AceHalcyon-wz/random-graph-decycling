# -*- coding: utf-8 -*-
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.verify_nonrank_cut import EDGES, N, A, is_pf


def main():
    circuits = []
    for mask in range(1, 1 << N):
        if is_pf(mask):
            continue
        minimal = True
        for v in range(N):
            if mask >> v & 1 and not is_pf(mask ^ (1 << v)):
                minimal = False
                break
        if minimal:
            circuits.append(mask)
    nc = len(circuits)
    rows = []
    rhs = []
    for v in range(N):
        row = np.zeros(nc + N)
        for i, c in enumerate(circuits):
            if c >> v & 1:
                row[i] = -1
        row[nc + v] = -1
        rows.append(row)
        rhs.append(-A[v])
    obj = np.zeros(nc + N)
    for i, c in enumerate(circuits):
        obj[i] = -(c.bit_count() - 1)
    obj[nc:] = -1
    res = linprog(obj, A_ub=np.array(rows), b_ub=np.array(rhs), bounds=[(0, None)] * (nc + N), method="highs")
    assert res.success
    D = 210
    lr = [Fraction(int(round(v * D)), D) for v in res.x[:nc]]
    mr = [Fraction(int(round(v * D)), D) for v in res.x[nc:]]
    cover = [sum(lr[i] for i, c in enumerate(circuits) if c >> v & 1) + mr[v] for v in range(N)]
    bound = sum(lr[i] * (circuits[i].bit_count() - 1) for i in range(nc)) + sum(mr)
    exact_ok = all(cover[v] >= A[v] for v in range(N)) and bound >= 5
    out = {
        "circuits": circuits,
        "lambda": [str(v) for v in lr],
        "mu": [str(v) for v in mr],
        "cover": [str(v) for v in cover],
        "bound": str(bound),
        "exact_ok": exact_ok,
        "raw_value": float(-res.fun),
    }
    p = ROOT / "decycling_results/finiten/r2472_nonrank_cut_derivation.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
