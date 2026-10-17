# -*- coding: utf-8 -*-
"""R1313: model discrimination test for the (L) evidence from finite-n spectra.

(L)  <=>  log N_{k_max} = o(n)  <=>  rate(n) := log N_{k_max} / n -> 0.

The 16-seed extension of the exact spectra (n=31, 32 for c=3 and c=4) makes
a straight OLS of log N_{k_max} on n nominally significant at c=4
(+0.082 +- 0.019).  Before reading that as evidence AGAINST (L) one must
check model specification: a sublinear (e.g. logarithmic) growth is
compatible with (L) and, on a window as short as n in [18, 32], is nearly
indistinguishable from a slow linear growth.  This script quantifies that
degeneracy and turns it into a discrimination budget:

  M1 (linear, (L)-violating if s > 0):  log N = b + s n
  M2 (logarithmic, (L)-compatible):     log N = b + a log n
  M3 (joint):                           log N = b + a log n + s n

and reports, per c:
  * equal-seed (D-75) per-n statistics over 16 seeds;
  * fitted (s, se_s) under M1  -> the asymptotic-rate reading;
  * SSE / AIC of M1 vs M2 -> which shape the window actually supports;
  * the separation Delta(n) = |M1(n) - M2(n)| and the smallest n at which
    Delta(n) >= 3 * se of an S-seed mean  (the discrimination budget);
  * the implied (L) upper bound: 2-sigma upper limit on the asymptotic rate.

ASCII only.  Run:  python research/r1309c_rate_models.py
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.paths import out  # noqa: E402

H_KQ = {3.0: 0.3954, 4.0: 0.5179}
SEEDS = 16


def load(c):
    data = {}
    for f in sorted((ROOT / "decycling_results" / "finiten").glob("pf_*_n*_c%d0_*.json" % int(c))):
        if "aggregate" in f.name:
            continue
        try:
            d = json.loads(f.read_text(encoding="utf-8"))
        except Exception:
            continue
        n = d.get("n")
        if n is None or "Npf" not in d:
            continue
        data.setdefault(n, []).append(d)
    for n in data:
        data[n].sort(key=lambda d: d.get("seed", -1))
    return data


def logN(d):
    Npf = d["Npf"]
    kmax = max(k for k in range(len(Npf)) if Npf[k] > 0)
    return math.log(float(Npf[kmax]))


def ols(X, y):
    """X: (m, p) design (intercept included by caller)."""
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ coef
    r = y - yhat
    sse = float(r @ r)
    m, p = X.shape
    dof = max(m - p, 1)
    s2 = sse / dof
    cov = s2 * np.linalg.pinv(X.T @ X)
    return coef, np.sqrt(np.diag(cov)), sse, m, p


def aic(sse, m, p):
    return m * math.log(max(sse, 1e-12) / m) + 2 * p


def main():
    rep = {}
    for c in (3.0, 4.0):
        data = load(c)
        ns = sorted(n for n in data if n >= 18 and len(data[n]) >= SEEDS)
        print("\n=========== c=%.0f  (window n=%s, %d seeds each) ===========" % (c, ns, SEEDS), flush=True)
        ns_a = np.array(ns, float)
        y = np.array([float(np.mean([logN(d) for d in data[n][:SEEDS]])) for n in ns])
        sd = np.array([float(np.std([logN(d) for d in data[n][:SEEDS]], ddof=1)) for n in ns])
        sem = sd / math.sqrt(SEEDS)
        for i, n in enumerate(ns):
            print("   n=%2d  mean logN=%.3f  sd=%.3f  sem=%.3f  rate=%.4f" % (n, y[i], sd[i], sem[i], y[i] / n), flush=True)
        sd_pool = float(np.sqrt(np.mean(sd ** 2)))
        print("   pooled within-n sd = %.3f  (sem of a %d-seed mean = %.3f)" % (sd_pool, SEEDS, sd_pool / math.sqrt(SEEDS)), flush=True)

        # ---- M1: linear ----
        X1 = np.vstack([np.ones_like(ns_a), ns_a]).T
        c1, se1, sse1, m, p1 = ols(X1, y)
        # ---- M2: logarithmic ----
        X2 = np.vstack([np.ones_like(ns_a), np.log(ns_a)]).T
        c2, se2, sse2, _, p2 = ols(X2, y)
        # ---- M3: joint ----
        X3 = np.vstack([np.ones_like(ns_a), np.log(ns_a), ns_a]).T
        c3, se3, sse3, _, p3 = ols(X3, y)
        print("   M1 linear : logN = %.3f + %+.4f n        (se_s %.4f)  SSE=%.4f AIC=%.3f" % (c1[0], c1[1], se1[1], sse1, aic(sse1, m, p1)), flush=True)
        print("   M2 log    : logN = %.3f + %+.4f log n   (se_a %.4f)  SSE=%.4f AIC=%.3f" % (c2[0], c2[1], se2[1], sse2, aic(sse2, m, p2)), flush=True)
        print("   M3 joint  : a=%+.4f (se %.4f), s=%+.4f (se %.4f)     SSE=%.4f AIC=%.3f" % (c3[1], se3[1], c3[2], se3[2], sse3, aic(sse3, m, p3)), flush=True)
        print("   dAIC(M1-M2) = %+.3f  -> %s" % (aic(sse1, m, p1) - aic(sse2, m, p2),
                                                 "shape NOT resolvable on this window" if abs(aic(sse1, m, p1) - aic(sse2, m, p2)) < 2 else "one shape favored"), flush=True)

        # ---- (L) reading from M1 ----
        s, ses = float(c1[1]), float(se1[1])
        z = s / ses if ses > 0 else 0.0
        up = s + 2 * ses
        print("   (L) reading: asymptotic rate  s = %+.4f +- %.4f  (z=%+.2f)  2-sigma upper bound = %.4f" % (s, ses, z, up), flush=True)
        print("   H(kappa_q) = %.4f ; annealed reference = %.5f" % (H_KQ[c], H_KQ[c] - (0.13095 if c == 3.0 else 0.21142)), flush=True)

        # ---- discrimination budget: smallest n with |M1(n)-M2(n)| >= 3*sem(S) ----
        f1 = lambda t: c1[0] + c1[1] * t
        f2 = lambda t: c2[0] + c2[1] * math.log(t)
        budget = {}
        for S in (16, 64, 256):
            need = 3.0 * sd_pool / math.sqrt(S)
            nstar = None
            t = float(ns[-1])
            while t < 4000:
                if abs(f1(t) - f2(t)) >= need:
                    nstar = t
                    break
                t += 1.0
            budget["S%d" % S] = {"need_separation": need, "n_star": nstar}
            print("   discrimination budget: S=%3d -> need Delta>=%.3f ; first resolvable n = %s" % (
                S, need, ("%.0f" % nstar) if nstar else ">4000"), flush=True)
        rep["c%d" % int(c)] = {"ns": ns, "mean_logN": y.tolist(), "sd": sd.tolist(),
                               "M1": {"b": float(c1[0]), "s": float(c1[1]), "se_s": float(se1[1]), "sse": sse1, "aic": aic(sse1, m, p1)},
                               "M2": {"b": float(c2[0]), "a": float(c2[1]), "se_a": float(se2[1]), "sse": sse2, "aic": aic(sse2, m, p2)},
                               "M3": {"a": float(c3[1]), "se_a": float(se3[1]), "s": float(c3[2]), "se_s": float(se3[2]), "sse": sse3, "aic": aic(sse3, m, p3)},
                               "rate_2sigma_upper": up, "z": z, "pooled_sd": sd_pool, "budget": budget,
                               "H_kappa_q": H_KQ[c]}
    p = out("finiten", "r1309c_rate_models.json")
    Path(p).write_text(json.dumps(rep, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    main()
