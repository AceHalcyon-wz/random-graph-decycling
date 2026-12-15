# -*- coding: utf-8 -*-
"""Exact integer extension of the ownership-LP floor set."""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.r1289c_entropy_lp import ownership_x
from research.r2472.lp_floor_extend import sample_er


def floor_milp(n, u, v, x, time_limit=120):
    m = len(u); nv = n + 2 * m
    rows = []; cols = []; vals = []; b = []; r = 0
    for ei in range(m):
        a = int(u[ei]); bb = int(v[ei])
        rows += [r, r, r, r]; cols += [a, bb, n + 2 * ei, n + 2 * ei + 1]
        vals += [1.0, 1.0, -1.0, -1.0]; b.append(1.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei, a]; vals += [1.0, -1.0]; b.append(0.0); r += 1
        rows += [r, r]; cols += [n + 2 * ei + 1, bb]; vals += [1.0, -1.0]; b.append(0.0); r += 1
    for vv in range(n):
        idx = np.flatnonzero((u == vv) | (v == vv))
        rows += [r] * (1 + len(idx))
        cols += [vv] + [n + 2 * e + (1 if v[e] == vv else 0) for e in idx]
        vals += [-1.0] + [1.0] * len(idx); b.append(0.0); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nv)).tocsr()
    c = np.zeros(nv); c[:n] = -1.0
    lb = np.zeros(nv); ub = np.ones(nv); ub[n:] = np.inf
    F = x >= 1 - 1e-7; Z = x <= 1e-7; P = ~(F | Z)
    lb[:n][F] = 1; ub[:n][Z] = 0
    integrality = np.zeros(nv, dtype=np.uint8); integrality[:n][P] = 1
    res = milp(c, integrality=integrality, bounds=Bounds(lb, ub),
               constraints=LinearConstraint(A, -np.inf, np.array(b)),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    return res


def main():
    rng = np.random.default_rng(24725)
    out = []
    for n in (800, 1600, 3200):
        edges = sample_er(n, 3.0, rng); u, v = edges[:, 0], edges[:, 1]
        lp, x = ownership_x(n, u, v)
        t0 = time.time(); res = floor_milp(n, u, v, x, time_limit=120)
        row = {"n": n, "lp": lp, "success": bool(res.success), "status": int(res.status),
               "message": res.message, "fun": None if res.fun is None else float(res.fun),
               "sec": time.time() - t0}
        if res.x is not None:
            K = int(round(res.x[:n].sum()))
            row.update({"K": K, "K_n": K / n, "E0_n": 1 - K / n,
                        "gap_to_kappa": 0.865201 - K / n, "ip_gap": lp - K})
        out.append(row); print(json.dumps(row), flush=True)
    p = ROOT / "decycling_results/finiten/r2472_lp_floor_milp.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
