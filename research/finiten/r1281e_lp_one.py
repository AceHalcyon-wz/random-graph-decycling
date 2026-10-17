# -*- coding: utf-8 -*-
"""R1281e: single-point ipm LP solve (one (n, seed) per invocation, own JSON).
Usage: python -u research/finiten/r1281e_lp_one.py <n> <seed> <tlim_sec> <tag>
Saves decycling_results/finiten/r1281e_<tag>.json for this point only.
ASCII only.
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
    n = int(sys.argv[1]); seed = int(sys.argv[2])
    tlim = float(sys.argv[3]); tag = sys.argv[4]
    c = 3.0
    l_lp = 0.1324
    print(f"[build] n={n} seed={seed} tlim={tlim}", flush=True)
    u, v = sample_er(n, c, 7919 * n + 13 * seed + 500)
    r, dt = solve(n, u, v, tlim)
    if r.status == 0:
        v1 = 1 - r.fun / n
        row = dict(n=n, seed=seed, m=int(u.size), status="ok", one_minus_lp=v1,
                   drift_vs_l_lp=v1 - l_lp, secs=dt)
        print(f"[ok] n={n} seed={seed} 1-LP*/n={v1:.6f} drift={v1-l_lp:+.6f} t={dt:.0f}s",
              flush=True)
    else:
        row = dict(n=n, seed=seed, m=int(u.size), status="status_%d" % r.status, secs=dt)
        print(f"[fail] n={n} seed={seed} status={r.status} t={dt:.0f}s", flush=True)
    fp = ROOT / "decycling_results" / "finiten" / ("r1281e_%s.json" % tag)
    fp.write_text(json.dumps({"round": "R1281e", "c": c, "l_lp": l_lp, "row": row},
                             indent=1), encoding="utf-8")
    print("saved:", fp, flush=True)


if __name__ == "__main__":
    main()
