# -*- coding: utf-8 -*-
"""R1281b: bounded-time large-n LP* drift probe (replaces the timed-out unbounded runs).

Same load-form LP as research/finiten/lp_load_field.py (sparse epigraph form), but with
HiGHS time_limit per solve and unbuffered progress prints.  Goal: extend the flatness
evidence for l_LP(c=3) = 1 - lim LP*/n beyond n = 12800 (falsification criterion of
R1179-A: LP*/n drift <= 0.005 at the tested scale).

ASCII only.  Run:  python -u research/finiten/r1281b_lp_bign.py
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


def load_form_lp_tl(n, u, v, tlim):
    m = u.size
    nv = m + 2 * n
    cobj = np.zeros(nv)
    cobj[:m] = 1.0
    cobj[m + n:] = 1.0
    eid = np.arange(m)
    rA = np.concatenate([2 * eid, 2 * eid, 2 * eid + 1, 2 * eid + 1])
    cA = np.concatenate([eid, m + u, eid, m + v])
    vA = np.concatenate([np.ones(m), -np.ones(m), np.ones(m), -np.ones(m)])
    bA = np.zeros(2 * m)
    vidx = np.arange(n)
    rB = np.concatenate([2 * m + u, 2 * m + v, 2 * m + vidx, 2 * m + vidx])
    cB = np.concatenate([eid, eid, m + vidx, m + n + vidx])
    vB = np.concatenate([-np.ones(2 * m), np.ones(n), -np.ones(n)])
    bB = -np.ones(n)
    A_ub = coo_matrix((np.concatenate([vA, vB]),
                       (np.concatenate([rA, rB]), np.concatenate([cA, cB]))),
                      shape=(2 * m + n, nv)).tocsr()
    b_ub = np.concatenate([bA, bB])
    bounds = [(0, None)] * m + [(0, None)] * n + [(0, 1)] * n
    t0 = time.time()
    r = linprog(cobj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs",
                options=dict(presolve=True, time_limit=float(tlim)))
    return r, time.time() - t0


def main():
    c = 3.0
    theta = 0.13480
    jobs = [(12800, 101), (16000, 102), (20000, 103)]
    tlim = 900
    rows = []
    for n, sd in jobs:
        u, v = sample_er(n, c, 7919 * n + 13 * sd + 300)
        print(f"[build] n={n} m={u.size}", flush=True)
        r, dt = load_form_lp_tl(n, u, v, tlim)
        if r.status == 0:
            lp_dens = r.fun / n
            row = dict(n=n, seed=sd, m=int(u.size), status="ok", lp_dens=lp_dens,
                       one_minus=1 - lp_dens, drift_vs_theta=1 - lp_dens - theta,
                       secs=dt)
            print(f"[ok] n={n} LP*/n={lp_dens:.6f} 1-LP*/n={1-lp_dens:.6f} "
                  f"drift_vs_locked={1-lp_dens-theta:+.6f} t={dt:.0f}s", flush=True)
        else:
            row = dict(n=n, seed=sd, m=int(u.size), status="status_%d" % r.status,
                       secs=dt)
            print(f"[fail] n={n} status={r.status} t={dt:.0f}s", flush=True)
        rows.append(row)
        fp = ROOT / "decycling_results" / "finiten" / "r1281b_lp_bign.json"
        fp.write_text(json.dumps({"round": "R1281b", "c": c, "theta": theta,
                                  "tlim": tlim, "rows": rows}, indent=1),
                      encoding="utf-8")
    print("saved:", fp, flush=True)


if __name__ == "__main__":
    main()
