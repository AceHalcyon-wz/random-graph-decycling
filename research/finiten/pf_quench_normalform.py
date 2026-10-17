# -*- coding: utf-8 -*-
"""R1066: quenched normal form of (U) from the exact zeta spectrum machine.

Normal form derived in this round:
    (U)  <=>  [ k -> log N_k concave on [0, k_max] ]  AND  [ a := slope at contact <= beta* ]
Equivalently, for a concrete graph define the *secant relaxation slope*
    sec_n := max_{k < k_max} log(N_k / N_{k_max}) / (k_max - k)
so that (U) holds for that graph  <=>  sec_n <= beta*(c).
This script measures sec_n, the concavity violation count, and the contact slope a
straight from the exact spectrum data (n <= 26), per n and per seed.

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
from decycling.paths import out          # noqa: E402

BETA_STAR = {3.0: 44.0, 4.0: 23.14, 6.0: 15.97, 8.0: 16.53, 10.0: 12.97}
THETA_RS = {3.0: 0.13480, 4.0: 0.21289, 6.0: 0.33452, 8.0: 0.41882, 10.0: 0.48370}


def main():
    files = sorted(glob.glob(str(ROOT / "decycling_results" / "finiten"
                                    / "pf_entropy_exact_*.json")))
    groups = defaultdict(list)
    for f in files:
        d = json.loads(Path(f).read_text(encoding="utf-8"))
        groups[(float(d["c"]), int(d["n"]))].append(d)
    print("[load] %d files, %d (c,n) groups" % (len(files), len(groups)), flush=True)

    outj = {"groups": {}, "by_c": {}}
    per_c = defaultdict(lambda: defaultdict(list))
    e0_ok = e0_bad = 0
    viol_tot = comp_tot = 0

    for (c, n) in sorted(groups):
        recs = groups[(c, n)]
        S = len(recs)
        secs, maxrat, slopes, kmaxs = [], [], [], []
        for d in recs:
            N = np.asarray(d["Npf"], dtype=float)
            pos = np.nonzero(N > 0)[0]
            kmax = int(pos[-1])
            # consistency: E0 = n - kmax ?
            if int(d.get("E0", -1)) == n - kmax:
                e0_ok += 1
            else:
                e0_bad += 1
            # concavity of k -> log N_k
            for k in range(1, kmax):
                if N[k - 1] > 0 and N[k + 1] > 0:
                    comp_tot += 1
                    if N[k] ** 2 < N[k - 1] * N[k + 1]:
                        viol_tot += 1
            # secant relaxation slope and contact slope
            kmaxs.append(kmax)
            lN = np.log(N[:kmax + 1])
            ks = np.arange(0, kmax)
            s = (lN[ks] - lN[kmax]) / (kmax - ks)
            secs.append(float(s.max()))
            maxrat.append(float(s.max()) * (kmax / max(1, kmax)))
            # contact slope: local fit of lN(kmax-j) vs j, j = 0..J
            J = min(5, kmax)
            j = np.arange(0, J + 1)
            y = lN[kmax - j]
            A = np.vstack([j, np.ones_like(j)]).T
            coef = np.linalg.lstsq(A, y, rcond=None)[0]
            slopes.append(float(-coef[0]))     # a > 0 since lN decreasing in j
        outj["groups"]["c%.0f_n%d" % (c, n)] = {
            "seeds": S, "sec_mean": float(np.mean(secs)), "sec_sd": float(np.std(secs)),
            "kmax_mean": float(np.mean(kmaxs)), "kmax_over_n": float(np.mean(kmaxs) / n),
            "a_contact_mean": float(np.mean(slopes)), "a_sd": float(np.std(slopes)),
        }
        per_c[c]["n"].append(n)
        per_c[c]["sec"].append(float(np.mean(secs)))
        per_c[c]["sec_sd"].append(float(np.std(secs)))
        per_c[c]["kq"].append(float(np.mean(kmaxs) / n))
        per_c[c]["a"].append(float(np.mean(slopes)))
        per_c[c]["aseed"].append(float(np.std(slopes)))
        per_c[c]["S"].append(S)
        print(" c=%.0f n=%2d S=%2d  k_max/n=%.4f  sec_n=%8.4f (sd %.4f)  a_contact=%.3f (sd %.3f)"
              % (c, n, S, np.mean(kmaxs) / n, np.mean(secs), np.std(secs),
                 np.mean(slopes), np.std(slopes)), flush=True)

    print("\n[gate] E0 = n - k_max consistency: ok=%d bad=%d" % (e0_ok, e0_bad), flush=True)
    print("[gate] concavity violations %d / %d pairs" % (viol_tot, comp_tot), flush=True)

    print("\n--- sec_n trend and (U) verdict (sec_n <= beta*) ---", flush=True)
    for c in sorted(per_c):
        ns = np.array(per_c[c]["n"], dtype=float)
        sc = np.array(per_c[c]["sec"], dtype=float)
        o = np.argsort(ns)
        ns, sc = ns[o], sc[o]
        bs = BETA_STAR.get(c, float("nan"))
        kq = 1.0 - THETA_RS.get(c, float("nan"))
        # fit sec_n = s_inf + b/n
        if len(ns) >= 3:
            X = np.vstack([np.ones_like(ns), 1.0 / ns]).T
            coef = np.linalg.lstsq(X, sc, rcond=None)[0]
            s_inf, b = float(coef[0]), float(coef[1])
        else:
            s_inf, b = float(sc[-1]), 0.0
        print(" c=%.0f  sec(n): %s" % (c, " ".join("%.3f" % x for x in sc)), flush=True)
        print("        sec_inf=%.4f (b=%.3f)  beta*=%.2f  margin=%.2fx  k_q(exp)=%.4f k_q(RS)=%.4f"
              % (s_inf, b, bs, bs / max(s_inf, 1e-12), float(np.array(per_c[c]["kq"])[-1]), kq),
              flush=True)
        outj["by_c"]["%.0f" % c] = {"n": per_c[c]["n"], "sec": per_c[c]["sec"],
                                    "sec_sd": per_c[c]["sec_sd"], "kq": per_c[c]["kq"],
                                    "a": per_c[c]["a"], "beta_star": bs,
                                    "sec_inf": s_inf, "b": b, "margin": bs / max(s_inf, 1e-12)}

    outj["gates"] = {"E0_kmax_ok": e0_ok, "E0_kmax_bad": e0_bad,
                     "concavity_violations": viol_tot, "concavity_pairs": comp_tot}
    outp = out("finiten", "pf_quench_normalform.json")
    Path(outp).write_text(json.dumps(outj, indent=0, default=float), encoding="utf-8")
    print("-> " + str(outp), flush=True)


if __name__ == "__main__":
    main()
