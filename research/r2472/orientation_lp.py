# -*- coding: utf-8 -*-
"""Fractional outdegree-one orientation LP for induced pseudoforests."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.lp_floor_extend import sample_er


def orientation_lp(n, u, v):
    m = len(u); nv = n + 2 * m
    c = np.zeros(nv); c[:n] = -1.0
    rows = []; cols = []; vals = []; b = []; r = 0
    for ei in range(m):
        a = int(u[ei]); bb = int(v[ei])
        rows += [r, r]; cols += [n + 2 * ei, a]; vals += [1.0, -1.0]; b.append(0.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei + 1, bb]; vals += [1.0, -1.0]; b.append(0.0); r += 1
        rows += [r, r, r, r]; cols += [a, bb, n + 2 * ei, n + 2 * ei + 1]
        vals += [1.0, 1.0, -1.0, -1.0]; b.append(1.0); r += 1
    for vv in range(n):
        idx = np.flatnonzero((u == vv) | (v == vv))
        rows += [r] * len(idx)
        cols += [n + 2 * e + (1 if v[e] == vv else 0) for e in idx]
        vals += [1.0] * len(idx); b.append(1.0); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()
    res = linprog(c, A_ub=A, b_ub=np.array(b), bounds=[(0, 1)] * n + [(0, None)] * (2 * m), method="highs")
    assert res.success
    return -res.fun, res.x[:n], res.x[n:].reshape(m, 2)


def main():
    rng = np.random.default_rng(24726)
    out = []
    for n in (400, 800, 1600, 3200):
        edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
        t0 = time.time(); lp, x, y = orientation_lp(n, u, v)
        frac = (x > 1e-7) & (x < 1 - 1e-7)
        row = {"n": n, "m": int(len(edges)), "lp": lp, "lp_n": lp / n,
               "E0_lb": 1 - lp / n, "ones": int((x >= 1 - 1e-7).sum()),
               "frac": int(frac.sum()), "zeros": int((x <= 1e-7).sum()),
               "sum_x_frac": float(x[frac].sum()), "sec": time.time() - t0}
        out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2472_orientation_lp.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
