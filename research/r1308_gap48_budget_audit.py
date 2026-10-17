# -*- coding: utf-8 -*-
"""R1308: GAP-48 budget audit -- corrected logical form + re-scored usage.

Context (R1238c / R1280): the sufficient condition for the (U) slope half-line
was recorded as

    (recorded)   max_k | log( N_k / E[N_k] ) |  <=  B_k,
                 B_k = beta* - log( kappa_q / (theta_RS * BO_k) ).

Correct reasoning:  log(N_{k+1}/N_k) = [u_{k+1}-u_k] + log(E_{k+1}/E_k),
with u_k := log N_k - log E[N_k];  E-ratio >= theta_RS*BO_k/kappa_q gives
log(E_{k+1}/E_k) >= -b_k; hence the slope condition follows from

    (corrected)  osc_k u_k := max_k u_k - min_k u_k  <=  min_k ( beta* - b_k ).

"max_k |u_k| <= B_k" is NOT sufficient by itself (counterexample: u jumps from
+B to -B; then u_{k+1}-u_k = -2B < -B).  The half-range form
"max_k |u_k| <= B_k/2" is sufficient.  If the deviations are one-sided
(u_k <= 0 for all k, an empirical property to be tested), the recorded form
coincides with the corrected one.

This script re-reads the same landed exact spectra (pf_lean / pf_entropy_exact
families) and, using the SAME F26 machine as R1280 (imported), reports per
graph:
  * slope slack  = beta* - max_{k<k_max} log(N_k/N_{k+1})   (direct certificate)
  * u_max, u_min, osc, and the two usage scores:
      usage_rec  = max|u| / B_min          (as recorded in R1280)
      usage_corr = osc / B_min             (corrected)
  * one-sidedness flag (u_max <= 0 ?)

ASCII only.  Run:  python research/r1308_gap48_budget_audit.py
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.paths import out  # noqa: E402
import research.r1280_gap48_f26_table as r1280  # noqa: E402


def audit():
    lnN0 = r1280.build_lnN0(r1280.KMAX)
    print("[build] lnN0_pf(k,e), k<=%d  (same machine as R1280)" % r1280.KMAX, flush=True)
    CONST = {3.0: (0.1348, 0.8652, 44.0), 4.0: (0.21289, 0.78711, 23.14)}
    PAIRS = [(3.0, 26, "pf_lean_n%d_c30_%d.json"),
             (3.0, 28, "pf_lean_n%d_c30_%d.json"),
             (3.0, 30, "pf_lean_n%d_c30_%d.json"),
             (3.0, 31, "pf_lean_n%d_c30_%d.json"),
             (4.0, 22, "pf_entropy_exact_n%d_c40_%d.json"),
             (4.0, 24, "pf_entropy_exact_n%d_c40_%d.json"),
             (4.0, 31, "pf_lean_n%d_c40_%d.json")]
    out_rows = []
    for c, n, pat in PAIRS:
        theta_RS, kappa_q, beta_star = CONST[c]
        p = c / n
        lnE = {k: r1280.logE_Nk(n, c, k, lnN0) for k in range(0, n + 1)}
        B = {}
        for k in range(1, n + 1):
            BO = (1 - p) ** k + k * p * (1 - p) ** (k - 1)
            B[k] = beta_star - math.log(kappa_q / (theta_RS * BO))
        seeds = []
        for s in range(20):
            f = ROOT / "decycling_results" / "finiten" / (pat % (n, s))
            if f.exists():
                seeds.append(json.loads(f.read_text(encoding="utf-8")))
        if not seeds:
            print("[c=%.0f n=%d] no data yet" % (c, n), flush=True)
            continue
        per = []
        for d in seeds:
            Npf = d["Npf"]
            kmax = max(k for k in range(len(Npf)) if Npf[k] > 0)
            u = {}
            for k in range(1, len(Npf)):
                if Npf[k] > 0:
                    u[k] = math.log(Npf[k]) - lnE[k]
            ks = sorted(u)
            umax = max(u.values())
            umin = min(u.values())
            osc = umax - umin
            # direct slope slack: beta* - max_{k<kmax} log(N_k/N_{k+1})
            Rk = max(math.log(Npf[k]) - math.log(Npf[k + 1])
                     for k in range(1, kmax) if Npf[k] > 0)
            Bmin = min(B[k] for k in ks)
            per.append({"seed": d["seed"], "k_max": kmax, "N_kmax": Npf[kmax],
                        "u_max": umax, "u_min": umin, "osc": osc,
                        "usage_rec": max(abs(v) for v in u.values()) / Bmin,
                        "usage_corr": osc / Bmin,
                        "slope_slack": beta_star - Rk,
                        "one_sided": umax <= 0.0,
                        "R_max": Rk, "B_min": Bmin})
        agg = {
            "c": c, "n": n, "seeds": len(per), "beta_star": beta_star,
            "usage_rec_range": [min(r["usage_rec"] for r in per),
                                max(r["usage_rec"] for r in per)],
            "usage_corr_range": [min(r["usage_corr"] for r in per),
                                 max(r["usage_corr"] for r in per)],
            "osc_range": [min(r["osc"] for r in per), max(r["osc"] for r in per)],
            "u_max_range": [min(r["u_max"] for r in per), max(r["u_max"] for r in per)],
            "slope_slack_min": min(r["slope_slack"] for r in per),
            "slope_slack_mean": sum(r["slope_slack"] for r in per) / len(per),
            "all_slope_ok": all(r["slope_slack"] > 0 for r in per),
            "one_sided_all": all(r["one_sided"] for r in per),
            "B_min": min(r["B_min"] for r in per),
        }
        out_rows.append(agg)
        print("[c=%.0f n=%2d] S=%2d  usage_rec<=%.1f%%  usage_corr<=%.1f%%  osc<=%.2f/%.1f"
              "  u_max<=%.2f (one-sided=%s)  slope_slack_min=%.2f  OK=%s"
              % (c, n, agg["seeds"], 100 * agg["usage_rec_range"][1],
                 100 * agg["usage_corr_range"][1], agg["osc_range"][1], agg["B_min"],
                 agg["u_max_range"][1], agg["one_sided_all"], agg["slope_slack_min"],
                 agg["all_slope_ok"]), flush=True)
    res = {"round": "R1308", "date": "2026-10-09",
           "note": "corrected GAP-48 sufficient form: osc <= B_min (equiv. max|u| <= B_min/2)",
           "rows": out_rows}
    p = out("finiten", "r1308_gap48_budget_audit.json")
    Path(p).write_text(json.dumps(res, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    audit()
