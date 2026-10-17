# -*- coding: utf-8 -*-
"""R1077 (P1a-facing): SCALING-window estimator of the contact slope a.

GAP-15 problem: the fixed-j estimator a_J = (1/j)log(N_{kmax}/N_{kmax-j}) is
J-dependent (j must satisfy 1 << j << n, unreachable at n<=28).  Fix by using a
SCALING window h = eps*n and extrapolating in n:

    a_eps(n) := (1/h)[ log N_{kmax} - log N_{kmax-h} ],  h = ceil(eps*n)

and report a_eps(n) for eps = 0.05/0.10/0.20 plus the 1/n extrapolation, against
|A'(kappa_q)| (annealed slope) and beta*.  Also: N_kmax distribution and
theta = k_max - kappa_q*n.  Data: the exact zeta spectra (n <= 28).

ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import glob
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                                       # noqa: E402

BETA_STAR = {3.0: 44.0, 4.0: 23.14}
THETA_RS = {3.0: 0.13480, 4.0: 0.21289}


def dA(c):
    kq = 1.0 - THETA_RS[c]
    return abs(math.log(c * (1 - kq)) - c * kq + 1.0)


def main():
    files = sorted(glob.glob(str(ROOT / "decycling_results" / "finiten"
                                    / "pf_entropy_exact_*.json")))
    groups = defaultdict(list)
    for f in files:
        d = json.loads(Path(f).read_text(encoding="utf-8"))
        groups[(float(d["c"]), int(d["n"]))].append(d)
    res = {"by_c": {}}
    for c in (3.0, 4.0):
        kq = 1.0 - THETA_RS[c]
        print("\n=== c=%.0f  kappa_q=%.4f  |A'(kappa_q)|=%.4f  beta*=%.2f ==="
              % (c, kq, dA(c), BETA_STAR[c]), flush=True)
        print("   n   S   k_max/n   N_kmax(mean,max)   theta=kmax-kq*n    a_05    a_10    a_20",
              flush=True)
        rows = []
        for n in sorted(nn for (cc, nn) in groups if cc == c):
            recs = groups[(c, n)]
            A = {e: [] for e in (0.05, 0.10, 0.20)}
            kmaxs, nmax, thetas = [], [], []
            for d in recs:
                N = np.asarray(d["Npf"], dtype=float)
                kmax = int(np.nonzero(N > 0)[0][-1])
                kmaxs.append(kmax)
                nmax.append(N[kmax])
                thetas.append(kmax - kq * n)
                lN = np.log(N)
                for e in A:
                    h = max(1, int(round(e * n)))
                    if kmax - h >= 0 and N[kmax - h] > 0:
                        A[e].append((lN[kmax] - lN[kmax - h]) / h)
            if not A[0.05]:
                continue
            print("  %3d  %2d   %.4f   %6.1f,%-7.0f  %+7.2f (%+.2f)   %.4f  %.4f  %.4f"
                  % (n, len(recs), np.mean(kmaxs) / n, np.mean(nmax), np.max(nmax),
                     np.mean(thetas), np.std(thetas), np.mean(A[0.05]),
                     np.mean(A[0.10]), np.mean(A[0.20])), flush=True)
            rows.append({"n": n, "S": len(recs), "kq_emp": float(np.mean(kmaxs) / n),
                         "Nkmax_mean": float(np.mean(nmax)), "Nkmax_max": float(np.max(nmax)),
                         "theta_mean": float(np.mean(thetas)),
                         "theta_sd": float(np.std(thetas)),
                         "a05": float(np.mean(A[0.05])), "a10": float(np.mean(A[0.10])),
                         "a20": float(np.mean(A[0.20])),
                         "a05_sd": float(np.std(A[0.05]))})
        big = [r for r in rows if r["n"] >= 20]
        fits = {}
        for key in ("a05", "a10", "a20"):
            if len(big) >= 3:
                xx = np.array([1.0 / r["n"] for r in big])
                yy = np.array([r[key] for r in big])
                cf = np.polyfit(xx, yy, 1)
                fits[key] = float(cf[1])
        print("  -> 1/n 外推: a05=%.4f a10=%.4f a20=%.4f   (n>=20 点, k=%s)"
              % (fits.get("a05", float("nan")), fits.get("a10", float("nan")),
                 fits.get("a20", float("nan")), [r["n"] for r in big]), flush=True)
        res["by_c"]["%.0f" % c] = {"rows": rows, "fits": fits, "abs_dA": dA(c),
                                   "beta_star": BETA_STAR[c]}
    p = out("finiten", "pf_contact_slope_scaling.json")
    Path(p).write_text(json.dumps(res, indent=0, default=float), encoding="utf-8")
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
