# -*- coding: utf-8 -*-
"""R1068: sharp annealed-saddle test (fixes the tau<=40 truncation of R1065).

Derived normal form (this round):
    (1/k) log S(k) = M(kappa) - c kappa/2,   M(lambda) := max_{xi in [0,1]} [ghat(xi) + xi log lambda]
    ghat(xi) := lim_k [ g_k(xi) - xi log k ],  lambda = c kappa.
Falsifiable prediction (equivalent to theorem B's rate):
    M(lambda) = log lambda + 1/(2 lambda)   <=>   xi*(lambda) = 1 - 1/(2 lambda)
i.e. the annealed saddle sits at e* = k - n/(2c)  (tau* = n/(2c) = Theta(n), NOT O(1)),
with induced density e*/k = 1 - 1/(2 c kappa).

Data source: decycling_results/finiten/pf_n0_rate_large.json  (K=400, full xi grid).
ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                                   # noqa: E402

SRC = ROOT / "decycling_results" / "finiten" / "pf_n0_rate_large.json"


def H(x):
    return -x * math.log(x) - (1 - x) * math.log(1 - x) if 0 < x < 1 else 0.0


def A_rate(kappa, c):
    return H(kappa) - c * kappa ** 2 / 2 + kappa * math.log(c * kappa) + 1.0 / (2 * c)


def main():
    d = json.loads(SRC.read_text(encoding="utf-8"))
    rows = {int(r["k"]): (np.asarray(r["xi"]), np.asarray(r["g"])) for r in d["rows"]}
    print("[load] K=%d rows=%s" % (d["K"], sorted(rows)), flush=True)

    ks = sorted(rows)
    res = {"K": d["K"], "rows": {}}

    for c in (3.0, 4.0):
        print("\n=== c=%.0f : sharp saddle test  xi* = 1 - 1/(2 lambda) ===" % c, flush=True)
        print("  k  kappa   lambda  xi*_pred  xi*_grid  argmax_gap   M_grid   M_pred     diff",
              flush=True)
        for k in ks:
            xi, g = rows[k]
            ghat = g - xi * math.log(k)          # = g - xi log k
            for kappa in (0.70, 0.75, 0.80, 0.85, 0.90):
                lam = c * kappa
                h = ghat + xi * math.log(lam)
                j = int(np.argmax(h))
                m_grid = float(h[j])
                m_pred = math.log(lam) + 1.0 / (2 * lam)
                xi_pred = 1.0 - 1.0 / (2 * lam)
                Fann = H(kappa) - c * kappa ** 2 / 2 + kappa * m_grid
                print("  %3d %.2f  %6.3f    %.4f    %.4f    %+.4f   %+.5f  %+.5f  %+.2e"
                      % (k, kappa, lam, xi_pred, xi[j], xi[j] - xi_pred, m_grid, m_pred,
                         m_grid - m_pred), flush=True)
                res["rows"].setdefault("c%.0f" % c, {})["%.2f_%d" % (kappa, k)] = {
                    "lambda": lam, "xi_pred": xi_pred, "xi_grid": float(xi[j]),
                    "M_grid": m_grid, "M_pred": m_pred, "F_ann": Fann,
                    "A": A_rate(kappa, c), "F_minus_A": Fann - A_rate(kappa, c)}

    print("\n=== convergence of ghat(xi) at xi = 1 - 1/(2 lambda): k-dependence ===", flush=True)
    for c in (3.0, 4.0):
        for kappa in (0.75, 0.85):
            lam = c * kappa
            xi_target = 1.0 - 1.0 / (2 * lam)
            vals = []
            for k in ks:
                xi, g = rows[k]
                ghat = g - xi * math.log(k)
                vals.append("%d:%.4f" % (k, float(np.interp(xi_target, xi, ghat))))
            print("  c=%.0f kappa=%.2f  xi*=%.4f  ghat(xi*) by k: %s"
                  % (c, kappa, xi_target, "  ".join(vals)), flush=True)
            res.setdefault("ghat_conv", {})["c%.0f_k%.2f" % (c, kappa)] = {
                "xi_target": xi_target, "vals": vals}

    outp = out("finiten", "pf_anneal_saddle2.json")
    Path(outp).write_text(json.dumps(res, indent=0, default=float), encoding="utf-8")
    print("-> " + str(outp), flush=True)


if __name__ == "__main__":
    main()
