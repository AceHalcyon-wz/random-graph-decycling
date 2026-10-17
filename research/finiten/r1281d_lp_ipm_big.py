# -*- coding: utf-8 -*-
"""R1281d: extended ipm sweep for R1179-A falsification test.
highs-ipm solves the load-form LP in ~10-30 s at n = 2e4 (vs >900 s timeout for the
default simplex path), so we can push to n = 4e4 / 8e4 with multiple seeds.

Pre-registered criterion (R1179-A): LP*/n drift <= 0.005 at the tested scale.
Report 1 - LP*/n vs locked l_LP(c=3) = 0.1324 (and vs theta_RS = 0.1348).

ASCII only.  Run:  python -u research/finiten/r1281d_lp_ipm_big.py
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.finiten.lp_load_field import sample_er  # noqa: E402


def solve(n, u, v, tlim):
    m = u.size
    nv = m + 2 * n
    cobj = np.zeros(nv)
    cobj[:m] = 1.0
    cobj[m + n:] = 1.0
    eid = np.arange(m)
    rA = np.concatenate([2 * eid, 2 * eid, 2 * eid + 1, 2 * eid + 1])
    cA = np.concatenate([eid, m + u, eid, m + v])
    vA = np.concatenate([np.ones(m), -np.ones(m), np.ones(m), -np.ones(m)])
    vidx = np.arange(n)
    rB = np.concatenate([2 * m + u, 2 * m + v, 2 * m + vidx, 2 * m + vidx])
    cB = np.concatenate([eid, eid, m + vidx, m + n + vidx])
    vB = np.concatenate([-np.ones(2 * m), np.ones(n), -np.ones(n)])
    A_ub = coo_matrix((np.concatenate([vA, vB]),
                       (np.concatenate([rA, rB]), np.concatenate([cA, cB]))),
                      shape=(2 * m + n, nv)).tocsr()
    b_ub = np.concatenate([np.zeros(2 * m), -np.ones(n)])
    bounds = [(0, None)] * m + [(0, None)] * n + [(0, 1)] * n
    t0 = time.time()
    r = linprog(cobj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs-ipm",
                options=dict(time_limit=float(tlim)))
    return r, time.time() - t0


def main():
    c = 3.0
    l_lp = 0.1324
    theta = 0.13480
    rows = []
    fp = ROOT / "decycling_results" / "finiten" / "r1281d_lp_ipm_big.json"
    for n in (20000, 40000, 80000):
        for sd in range(3):
            u, v = sample_er(n, c, 7919 * n + 13 * sd + 500)
            print(f"[build] n={n} sd={sd} m={u.size}", flush=True)
            r, dt = solve(n, u, v, 600)
            if r.status == 0:
                v1 = 1 - r.fun / n
                row = dict(n=n, seed=sd, m=int(u.size), status="ok", one_minus_lp=v1,
                           drift_vs_l_lp=v1 - l_lp, drift_vs_theta=v1 - theta, secs=dt)
                print(f"[ok] n={n} sd={sd} 1-LP*/n={v1:.6f} vs l_LP={v1-l_lp:+.6f} "
                      f"t={dt:.0f}s", flush=True)
            else:
                row = dict(n=n, seed=sd, m=int(u.size), status="status_%d" % r.status,
                           secs=dt)
                print(f"[fail] n={n} sd={sd} status={r.status} t={dt:.0f}s", flush=True)
            rows.append(row)
            fp.write_text(json.dumps({"round": "R1281d", "c": c, "l_lp": l_lp,
                                      "theta_RS": theta, "rows": rows}, indent=1),
                          encoding="utf-8")
    # summary
    ok = [r for r in rows if r["status"] == "ok"]
    if ok:
        vals = [r["one_minus_lp"] for r in ok]
        print("[summary] ok=%d  mean=%.6f  min=%.6f  max=%.6f  max|drift|=%.6f"
              % (len(ok), np.mean(vals), np.min(vals), np.max(vals),
                 max(abs(v - l_lp) for v in vals)), flush=True)
    print("saved:", fp, flush=True)


if __name__ == "__main__":
    main()
