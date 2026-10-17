# -*- coding: utf-8 -*-
"""R1067: b(12) high-K refinement (pending item from R1038/R1041).

b(d) = 1 - alpha1^F(inf): regular-graph first-moment threshold. The d=12 verdict
rests on b(12) (first measured at K<=1200 = 0.58419, no error bar). Refine a(K)
on K = 600..2400 and extrapolate with the two models of forest_vs_pf_threshold.

ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np                                        # noqa: E402
from decycling.paths import out                            # noqa: E402
from research.bounds.pseudoforest_firstmoment import (     # noqa: E402
    npf_log_table, threshold)


def fit_inf(Ks, vals):
    Ks = np.asarray(Ks, float)
    v = np.asarray(vals, float)
    XA = np.column_stack([np.ones_like(Ks), np.log(Ks) / Ks, 1.0 / Ks])
    XB = np.column_stack([np.ones_like(Ks), np.log(Ks) / Ks])
    oA = np.linalg.lstsq(XA, v, rcond=None)[0]
    oB = np.linalg.lstsq(XB, v, rcond=None)[0]
    return {"modelA": float(oA[0]), "residA": float(np.max(np.abs(XA @ oA - v))),
            "modelB": float(oB[0]), "residB": float(np.max(np.abs(XB @ oB - v)))}


def main():
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    Ks = [600, 900, 1200, 1800, 2400]
    res = {"d": d, "Ks": [], "aF": [], "status": {}}
    for K in Ks:
        t0 = time.time()
        try:
            Nlog = npf_log_table(d, K, forest_only=True)
            a = float(threshold(d, Nlog, K))
            res["Ks"].append(K)
            res["aF"].append(a)
            res["status"][str(K)] = "ok"
            print("d=%d K=%4d  alpha1_F=%.8f  b(K)=%.8f  [%.0fs]"
                  % (d, K, a, 1 - a, time.time() - t0), flush=True)
        except Exception as e:                                    # noqa: BLE001
            res["status"][str(K)] = "FAIL:%s" % type(e).__name__
            print("d=%d K=%4d  FAIL %r" % (d, K, e), flush=True)
        Path(out("firstmoment", "b12_refine_partial.json")).write_text(
            json.dumps(res, indent=1, default=float), encoding="utf-8")
    if len(res["Ks"]) >= 3:
        f = fit_inf(res["Ks"], res["aF"])
        res["fit"] = f
        res["b_inf_A"] = 1 - f["modelA"]
        res["b_inf_B"] = 1 - f["modelB"]
        print("\n[d=%d] b_inf(modelA)=%.8f (resid %.2e) | modelB=%.8f (resid %.2e)"
              % (d, res["b_inf_A"], f["residA"], res["b_inf_B"], f["residB"]), flush=True)
        print("[d=%d] first measurement (K<=1200) was 0.58419 -> drift %+.2e"
              % (d, res["b_inf_A"] - 0.58419), flush=True)
    outp = out("firstmoment", "b12_refine.json")
    Path(outp).write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print("-> " + str(outp), flush=True)


if __name__ == "__main__":
    main()
