# -*- coding: utf-8 -*-
"""R1082: vectorised alpha1 (b(d)) threshold + the pending b(12) refinement.

Hot spot diagnosed: threshold() calls fm_rate() ~345 times and fm_rate loops over
e = 0..k in PYTHON (O(k) per call).  Here the same sum is evaluated as a single
numpy vector over e (log-domain), with a GATE against the original scalar fm_rate.

usage: python research/bounds/b_threshold_lean.py d K1,K2,...
ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                                       # noqa: E402
from research.bounds.pseudoforest_firstmoment import (                # noqa: E402
    fm_rate, npf_log_table, lfact, lfalling, NEG)


def fm_rate_vec(alpha, d, Nlog, k):
    from math import lgamma as _lg
    n = k / alpha
    dn, dk = d * n, d * k
    from math import lgamma as _lg
    base = _lg(n + 1) - _lg(k + 1) - _lg(n - k + 1)
    lden = lfact(dn / 2.0)
    e = np.arange(0, k + 1)
    cross = dk - 2 * e
    Nk = Nlog[k, :k + 1]
    with np.errstate(invalid="ignore", divide="ignore"):
        ok = (cross >= 0) & (cross <= d * (n - k)) & np.isfinite(Nk)
    if not ok.any():
        return NEG
    cross = cross[ok]
    Nk = Nk[ok]
    fall = np.array([lfalling(d * (n - k), c) for c in cross], dtype=float)
    rest = np.array([lfact((d * (n - k) - c) / 2.0) for c in cross], dtype=float)
    with np.errstate(invalid="ignore"):
        val = Nk + fall + rest - lden
    fin = np.isfinite(val)
    if not fin.any():
        return NEG
    return (base + val[fin].max()) / n


def threshold_vec(d, Nlog, k):
    grid = np.linspace(0.05, 0.999, 300)
    vals = np.array([fm_rate_vec(a, d, Nlog, k) for a in grid])
    ok = np.where(vals >= 0)[0]
    if len(ok) == 0:
        return 0.0
    lo, hi = grid[ok[-1]], grid[min(ok[-1] + 1, len(grid) - 1)]
    if hi <= lo:
        return float(lo)
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if fm_rate_vec(mid, d, Nlog, k) >= 0:
            lo = mid
        else:
            hi = mid
    return float(0.5 * (lo + hi))


def fit_inf(Ks, vals):
    Ks = np.asarray(Ks, float)
    v = np.asarray(vals, float)
    XA = np.column_stack([np.ones_like(Ks), np.log(Ks) / Ks, 1.0 / Ks])
    XB = np.column_stack([np.ones_like(Ks), np.log(Ks) / Ks])
    oA = np.linalg.lstsq(XA, v, rcond=None)[0]
    oB = np.linalg.lstsq(XB, v, rcond=None)[0]
    return (float(oA[0]), float(np.max(np.abs(XA @ oA - v))),
            float(oB[0]), float(np.max(np.abs(XB @ oB - v))))


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    Ks = [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else "600,1200").split(",")]
    # GATE
    t0 = time.time()
    Ng = npf_log_table(5, 60, forest_only=True)
    bad = 0.0
    for a in (0.3, 0.5, 0.7, 0.9):
        for k in (10, 20, 30):
            r1 = fm_rate(a, 5, Ng, k)
            r2 = fm_rate_vec(a, 5, Ng, k)
            if np.isfinite(r1) and np.isfinite(r2):
                bad = max(bad, abs(r1 - r2))
    print("[gate] max |fm_rate - fm_rate_vec| = %.3e (d=5,K=60) [%.0fs]"
          % (bad, time.time() - t0), flush=True)
    if bad > 1e-9:
        raise SystemExit("GATE FAILED")

    res = {"d": d, "Ks": [], "bK": [], "gate": bad}
    for K in Ks:
        t1 = time.time()
        Nlog = npf_log_table(d, K, forest_only=True)
        a1 = threshold_vec(d, Nlog, K)
        res["Ks"].append(K)
        res["bK"].append(1.0 - a1)
        # D-12 / 5.1 partial dump: survives a power cut
        Path(out("firstmoment", "b_threshold_lean_d%d_partial.json" % d)).write_text(
            json.dumps(res, indent=1, default=float), encoding="utf-8")
        print("d=%d K=%4d  alpha1^F=%.8f  b(K)=%.8f  [%.0fs]"
              % (d, K, a1, 1 - a1, time.time() - t1), flush=True)
    if len(res["Ks"]) >= 3:
        mA, rA, mB, rB = fit_inf(res["Ks"], [1 - x for x in res["bK"]])
        print("\nd=%d  b_inf(modelA)=%.8f (resid %.1e) | modelB=%.8f (resid %.1e)"
              % (d, 1 - 0, rA, 1 - mB, rB), flush=True)
        res["fit"] = {"modelA": mA, "residA": rA, "modelB": mB, "residB": rB,
                      "b_infA": 1 - mA, "b_infB": 1 - mB}
        print("d=%d  b_inf = %.8f / %.8f   vs 首测 0.58419 ⟹ drift %+.2e / %+.2e"
              % (d, 1 - mA, 1 - mB, (1 - mA) - 0.58419, (1 - mB) - 0.58419), flush=True)
    p = out("firstmoment", "b_threshold_lean_d%d.json" % d)
    Path(p).write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
