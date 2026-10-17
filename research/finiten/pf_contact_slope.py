# -*- coding: utf-8 -*-
"""R1069: contact-slope extrapolation and the conjectured identity a = |A'(kappa_q)|.

Defined here:
  a_n    := contact slope of the quenched entropy, fitted from
            log N_{k_max - j},  j = 0..J   (robust to J; report J-sensitivity)
  sec_n  := max_{k<k_max} log(N_k/N_{k_max})/(k_max-k)   [minimal tangent slope]
  |A'|   := c*kappa_q - 1 - log(c*(1-kappa_q))  (annealed slope at the contact)
Conjecture R1069: a_n -> |A'(kappa_q)|, i.e. the annealed-quenched deficit has a
critical point at the contact point.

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
from decycling.paths import out                                   # noqa: E402

BETA_STAR = {3.0: 44.0, 4.0: 23.14}
THETA_RS = {3.0: 0.13480, 4.0: 0.21289}


def dA_at_kq(c):
    kq = 1.0 - THETA_RS[c]
    return abs(math.log(c * (1 - kq)) - c * kq + 1.0)


def main():
    files = sorted(glob.glob(str(ROOT / "decycling_results" / "finiten"
                                    / "pf_entropy_exact_*.json")))
    groups = defaultdict(list)
    for f in files:
        d = json.loads(Path(f).read_text(encoding="utf-8"))
        groups[(float(d["c"]), int(d["n"]))].append(d)
    outj = {"by_c": {}}
    for c in (3.0, 4.0):
        ns = sorted(n for (cc, n) in groups if cc == c)
        print("\n=== c=%.0f  |A'(kappa_q)| = %.4f   beta* = %.2f ==="
              % (c, dA_at_kq(c), BETA_STAR[c]), flush=True)
        print("   n   S   k_max/n   a(J=3)   a(J=5)   a(J=8)   sec_n", flush=True)
        rows = []
        for n in ns:
            recs = groups[(c, n)]
            a3, a5, a8, secs, kqs = [], [], [], [], []
            for d in recs:
                N = np.asarray(d["Npf"], dtype=float)
                kmax = int(np.nonzero(N > 0)[0][-1])
                kqs.append(kmax / n)
                lN = np.log(N[:kmax + 1])
                for J, acc in ((3, a3), (5, a5), (8, a8)):
                    J = min(J, kmax)
                    j = np.arange(0, J + 1, dtype=float)
                    coef = np.polyfit(j, lN[kmax - j.astype(int)], 1)
                    acc.append(-float(coef[0]))
                ks = np.arange(0, kmax)
                secs.append(float(((lN[ks] - lN[kmax]) / (kmax - ks)).max()))
            print("  %3d  %2d   %.4f   %.4f   %.4f   %.4f   %.4f"
                  % (n, len(recs), np.mean(kqs), np.mean(a3), np.mean(a5), np.mean(a8),
                     np.mean(secs)), flush=True)
            rows.append({"n": n, "S": len(recs), "kq": float(np.mean(kqs)),
                         "a_J3": float(np.mean(a3)), "a_J5": float(np.mean(a5)),
                         "a_J8": float(np.mean(a8)),
                         "a_sd": float(np.std(a8)), "sec": float(np.mean(secs))})
        # 1/n extrapolation of a_J8 on the largest four n
        big = [r for r in rows if r["n"] >= 18]
        if len(big) >= 3:
            xx = np.array([1.0 / r["n"] for r in big])
            yy = np.array([r["a_J8"] for r in big])
            coef = np.polyfit(xx, yy, 1)
            a_inf = float(coef[1])
            print("  -> a_inf (1/n fit, n>=18) = %.4f vs |A'(kappa_q)| = %.4f  ratio=%.3f"
                  % (a_inf, dA_at_kq(c), a_inf / dA_at_kq(c)), flush=True)
        else:
            a_inf = float("nan")
        outj["by_c"]["%.0f" % c] = {"rows": rows, "a_inf": a_inf,
                                    "abs_dA": dA_at_kq(c), "beta_star": BETA_STAR[c]}
    outp = out("finiten", "pf_contact_slope.json")
    Path(outp).write_text(json.dumps(outj, indent=0, default=float), encoding="utf-8")
    print("-> " + str(outp), flush=True)


if __name__ == "__main__":
    main()
