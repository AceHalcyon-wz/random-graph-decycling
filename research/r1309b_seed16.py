# -*- coding: utf-8 -*-
"""R1309(b): 16-seed robustness readings for the (L)-side exact spectra.

The n=31 / n=32 pf_lean runs have been extended from 8 to 16 seeds.  This
script produces the robustness table that goes into the R1309 row:

  (1) per (c, n) seed census;
  (2) split-half: seeds 0..7 vs seeds 8..15 as two INDEPENDENT 8-seed
      estimates (mean log N_{k_max}, rate = mean log N / n, sem) -- a real
      replication test rather than a nested one;
  (3) pooled 16-seed estimate with sem, and the 8-seed value already
      recorded in R1309 (seeds 0..7) for comparison;
  (4) trend test at the endpoint: 16-seed rate(n=31) vs rate(n=32) with
      the two-sample se, i.e. whether the endpoint still shows no upward
      drift (the (L) prediction is slope -> 0);
  (5) slope sensitivity: OLS on log N_{k_max} vs n over the asymptotic
      window n>=18 with the COMMON 8-seed count (D-75), then with the
      n=31,32 means replaced by their 16-seed values (flagged as
      unequal-seed sensitivity, not the primary reading).

ASCII only.  Run:  python research/r1309b_seed16.py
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
ANN = {3.0: 0.13095, 4.0: 0.21142}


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


def per_seed(d):
    Npf = d["Npf"]
    kmax = max(k for k in range(len(Npf)) if Npf[k] > 0)
    N = float(Npf[kmax])
    lc = math.lgamma(d["n"] + 1) - math.lgamma(kmax + 1) - math.lgamma(d["n"] - kmax + 1)
    return kmax, N, math.log(N), (lc - math.log(N)) / d["n"]


def stats(vals):
    v = np.asarray(vals, dtype=float)
    m = float(v.mean())
    sem = float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else 0.0
    return m, sem


def main():
    report = {}
    for c in (3.0, 4.0):
        data = load(c)
        ns = sorted(data)
        print("\n=== c=%.0f ===" % c, flush=True)
        print("  seed census: " + "  ".join("n=%d:%d" % (n, len(data[n])) for n in ns), flush=True)
        block = {}
        for n in ns:
            if len(data[n]) < 16:
                continue
            ps = [per_seed(d) for d in data[n]]
            lg = [p[2] for p in ps]
            lam = [p[3] for p in ps]
            Ns = [p[1] for p in ps]
            m8, s8 = stats(lg[:8])
            mA, sA = stats(lg[8:16])
            m16, s16 = stats(lg)
            la16, sla16 = stats(lam)
            rec = {"n": n, "S": 16,
                   "logN_8": m8, "sem_8": s8,
                   "logN_halfB": mA, "sem_halfB": sA,
                   "logN_16": m16, "sem_16": s16,
                   "rate_8": m8 / n, "rate_halfB": mA / n, "rate_16": m16 / n,
                   "lam16": la16, "sem_lam16": sla16,
                   "median_N": float(np.median(Ns)), "max_N": float(np.max(Ns)),
                   "gmean_N": float(np.exp(m16)),
                   "half_gap_se": abs(m8 - mA) / math.sqrt(s8 ** 2 + sA ** 2) if (s8 + sA) > 0 else 0.0}
            block[n] = rec
            print("  n=%2d  half A(0-7) logN=%.3f+-%.3f rate=%.4f | half B(8-15) logN=%.3f+-%.3f rate=%.4f | "
                  "16-seed logN=%.3f+-%.3f rate=%.4f | lam/n=%.4f+-%.4f | N med=%.1f max=%.0f  | |A-B|/se=%.2f"
                  % (n, m8, s8, rec["rate_8"], mA, sA, rec["rate_halfB"], m16, s16, rec["rate_16"],
                     la16, sla16, rec["median_N"], rec["max_N"], rec["half_gap_se"]), flush=True)
        # endpoint trend: rate(31) vs rate(32), 16 seeds each
        if 31 in block and 32 in block:
            d31, d32 = block[31], block[32]
            se = math.sqrt(d31["sem_16"] ** 2 / 31 ** 2 + d32["sem_16"] ** 2 / 32 ** 2)
            z = (d32["rate_16"] - d31["rate_16"]) / se if se > 0 else 0.0
            print("  endpoint drift: rate32 - rate31 = %+.4f  (se %.4f, z=%+.2f) -> %s"
                  % (d32["rate_16"] - d31["rate_16"], se, z,
                     "no upward trend" if z < 1.0 else "UPWARD (check)"), flush=True)
            block["endpoint_drift"] = {"delta": d32["rate_16"] - d31["rate_16"], "se": se, "z": z}
        # (5) slope: primary = common 8 seeds over n>=18; sensitivity = 16-seed endpoints
        rows = []
        for n in ns:
            if n < 18 or len(data[n]) < 8:
                continue
            lg = [per_seed(d)[2] for d in data[n][:8]]
            rows.append((n, float(np.mean(lg))))

        def ols(pairs):
            nn = np.array([p[0] for p in pairs], float)
            yy = np.array([p[1] for p in pairs], float)
            A = np.vstack([np.ones_like(nn), nn]).T
            coef, *_ = np.linalg.lstsq(A, yy, rcond=None)
            yhat = A @ coef
            dof = max(len(nn) - 2, 1)
            s2 = float(((yy - yhat) ** 2).sum() / dof)
            se = math.sqrt(s2 / float(((nn - nn.mean()) ** 2).sum()))
            return float(coef[1]), se

        s_pri, se_pri = ols(rows)
        sens = [(n, block[n]["logN_16"]) if n in block else (n, v) for n, v in rows]
        s_sen, se_sen = ols(sens)
        print("  slope [primary: 8 seeds, n=%d..%d] = %+.4f +- %.4f" % (rows[0][0], rows[-1][0], s_pri, se_pri), flush=True)
        print("  slope [sensitivity: 16-seed endpoints swapped in, unequal S] = %+.4f +- %.4f" % (s_sen, se_sen), flush=True)
        print("  (L) target H(kappa_q)=%.4f ; annealed=%.5f ; lam/n(16-seed, n=32)=%.4f"
              % (H_KQ[c], ANN[c], block.get(32, {}).get("lam16", float("nan"))), flush=True)
        report["c%d" % int(c)] = {"per_n": block, "slope_primary": s_pri, "se_primary": se_pri,
                                  "slope_sensitivity": s_sen, "se_sensitivity": se_sen,
                                  "H_kappa_q": H_KQ[c], "annealed": ANN[c],
                                  "window": [rows[0][0], rows[-1][0]]}
    p = out("finiten", "r1309b_seed16_robust.json")
    Path(p).write_text(json.dumps(report, indent=1), encoding="utf-8")
    print("->", p, flush=True)


if __name__ == "__main__":
    main()
