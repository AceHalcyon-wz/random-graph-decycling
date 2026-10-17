# -*- coding: utf-8 -*-
"""R1309: (L)-side evidence extension with the n=31 (n=32) exact spectra.

Zero new machine: reads all landed exact-spectrum JSONs (pf_lean_* /
pf_entropy_exact_*) for c=3 and c=4 and reports, with equal seed counts
(D-75) and per-n distributions (D-50):

  (a) log N_{k_max} regression vs n  (slope per vertex; (L) needs slope -> 0)
  (b) Sigma_Lambda^qu / n  =  [log C(n,k_max) - log N_{k_max}] / n
      ((L) <=> Sigma Lambda^qu / n -> H(kappa_q) = 0.3954;
       annealed reference = 0.13095)
  (c) N_{k_max} heavy-tail summary (mean/median/max, log spread)

ASCII only.  Run:  python research/r1309_spectrum_extension.py [maxseeds]
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from decycling.paths import out  # noqa: E402

H_KQ = {3.0: 0.3954, 4.0: 0.5179}      # H(kappa_q): c=3 kappa_q=0.8652; c=4 kappa_q=0.78711
ANN = {3.0: 0.13095, 4.0: 0.21142}     # Sigma Lambda^ann / n = H(kappa_q) - A(kappa_q)


def load(c):
    data = {}
    for f in sorted((ROOT / "decycling_results" / "finiten").glob("pf_*_n*_c%d0_*.json" % int(c))):
        name = f.name
        if "aggregate" in name:
            continue
        try:
            d = json.loads(f.read_text(encoding="utf-8"))
        except Exception:
            continue
        n = d.get("n")
        if n is None or "Npf" not in d:
            continue
        data.setdefault(n, []).append(d)
    return data


def main():
    ms = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    report = {}
    for c in (3.0, 4.0):
        data = load(c)
        ns = sorted(n for n in data if len(data[n]) >= 1)
        print("\n=== c=%.0f  (available n: %s) ===" % (c, ns), flush=True)
        rows = []
        for n in ns:
            ds = data[n][:ms]
            lg = []
            lam = []
            nk = []
            for d in ds:
                Npf = d["Npf"]
                kmax = max(k for k in range(len(Npf)) if Npf[k] > 0)
                lg.append(math.log(Npf[kmax]) if Npf[kmax] > 0 else 0.0)
                nk.append(Npf[kmax])
                lc = math.lgamma(n + 1) - math.lgamma(kmax + 1) - math.lgamma(n - kmax + 1)
                lam.append((lc - math.log(Npf[kmax])) / n)
            rows.append({"n": n, "S": len(ds), "mean_logN": float(np.mean(lg)),
                         "median_N": float(np.median(nk)), "max_N": int(np.max(nk)),
                         "mean_lam": float(np.mean(lam)), "std_lam": float(np.std(lam)),
                         "mean_kmax_over_n": float(np.mean([max(k for k in range(len(d["Npf"])) if d["Npf"][k] > 0) / n for d in ds]))})
            print("  n=%2d S=%2d  mean logN=%.3f  rate=%.4f  lam/n=%.4f  N med=%6.1f max=%6d  k_max/n=%.4f"
                  % (n, len(ds), rows[-1]["mean_logN"], rows[-1]["mean_logN"] / n,
                     rows[-1]["mean_lam"], rows[-1]["median_N"], rows[-1]["max_N"],
                     rows[-1]["mean_kmax_over_n"]), flush=True)
        # OLS slope on per-n means (equal weight per n); asymptotic window n>=18 with S>=8 (D-75)
        hi = [r for r in rows if r["n"] >= 18 and r["S"] >= 8]
        nn = np.array([r["n"] for r in hi], dtype=float)
        yy = np.array([r["mean_logN"] for r in hi])
        A = np.vstack([np.ones_like(nn), nn]).T
        coef, res_, _, _ = np.linalg.lstsq(A, yy, rcond=None)
        slope = coef[1]
        # se of slope (classical)
        yhat = A @ coef
        dof = max(len(nn) - 2, 1)
        s2 = float(((yy - yhat) ** 2).sum() / dof)
        se = math.sqrt(s2 / float(((nn - nn.mean()) ** 2).sum()))
        lamn = np.array([r["mean_lam"] for r in hi])
        hkq = H_KQ[c]
        print("  [fit n>=18,S>=8] log N_kmax = %.3f + %.4f n   (se %.4f, window %d..%d)"
              % (coef[0], slope, se, int(nn[0]), int(nn[-1])), flush=True)
        print("  [SigmaLambda/n window] mean=%.4f  range=[%.4f, %.4f] ; (L) target H(kappa_q)=%.4f  ann=%.5f"
              % (float(lamn.mean()), float(lamn.min()), float(lamn.max()), hkq, ANN[c]), flush=True)
        report["c%d" % int(c)] = {"rows": rows, "slope_logN": slope, "se_logN": se,
                                  "lam_mean_hi": float(lamn.mean()), "H_kappa_q": hkq,
                                  "annealed": ANN[c]}
    p = out("finiten", "r1309_spectrum_extension.json")
    Path(p).write_text(json.dumps(report, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    main()
