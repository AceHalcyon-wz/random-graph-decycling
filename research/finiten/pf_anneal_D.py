# -*- coding: utf-8 -*-
"""R1085: falsification test of the R1084 reading -- the annealed-quenched deficit

    D_n(kappa) := (1/n) [ log E[N_k] - mean_seed log N_k ]
must (R1084) vanish for kappa << kappa_q and reach A(kappa_q) ~= 0.264 at kappa_q.

E[N_k] is EXACT-in-k (EGF machine, no saddle approximation); N_k is the exact
spectrum measurement.  Data: decycling_results/finiten/pf_entropy_exact_n*_c30_*.json
usage: python research/finiten/pf_anneal_D.py c=3 n=26
ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import glob
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                                   # noqa: E402
from research.finiten.pf_anneal_exact import build, ln_Npf, NEG   # noqa: E402


def tpow(tcs, K, TMAX):
    Tp = [np.full(K + 1, NEG)]
    Tp[0][0] = 0.0
    for t in range(1, TMAX + 1):
        prev = Tp[t - 1]
        cur = np.full(K + 1, NEG)
        for i in range(K + 1):
            idx = np.arange(0, i + 1)
            c = prev[idx] + tcs[i - idx]
            fin = np.isfinite(c)
            if fin.any():
                cc = c[fin]
                cur[i] = cc.max() + math.log(np.exp(cc - cc.max()).sum())
        Tp.append(cur - math.log(t))
    return Tp


def main():
    a = dict(x.split("=") for x in sys.argv[1:]) if len(sys.argv) > 1 else {}
    c = float(a.get("c", "3"))
    n = int(a.get("n", "26"))
    fs = sorted(glob.glob(str(ROOT / "decycling_results" / "finiten"
                                 / ("pf_entropy_exact_n%d_c%d_*.json" % (n, int(10 * c))))))
    fs += sorted(glob.glob(str(ROOT / "decycling_results" / "finiten"
                                  / ("pf_lean_n%d_c%d_*.json" % (n, int(10 * c))))))
    recs = [json.loads(Path(f).read_text(encoding="utf-8")) for f in fs]
    L = min(len(r["Npf"]) for r in recs)
    M = np.array([r["Npf"][:L] for r in recs], dtype=float)
    M = M[:, :n + 1]
    with np.errstate(divide="ignore"):
        logM = np.where(M > 0, np.log(np.maximum(M, 1e-300)), np.nan)
    bar = np.nanmean(logM, axis=0)                     # mean_seed log N_k
    S = M.shape[0]

    K, TMAX = 40, 34
    tcs, E = build(K)
    Tp = tpow(tcs, K, TMAX)
    p = c / n
    print("c=%.0f n=%d  seeds=%d" % (c, n, S), flush=True)
    print("  k  kappa    (1/n)logE[Nk]   H_q(meas)   D_n      n*D_n   trunc_resid", flush=True)
    rows = []
    for k in range(4, min(TMAX - 1, n) + 1):
        if not np.isfinite(bar[k]):
            continue
        v = []
        for tau in range(0, min(TMAX, k) + 1):
            lN = ln_Npf(k, tau, Tp, E)
            if np.isfinite(lN):
                v.append(lN + (k - tau) * math.log(p)
                         + (math.comb(k, 2) - k + tau) * math.log1p(-p))
        arr = np.array(v)
        mx = arr.max()
        lE = (math.log(math.comb(n, k)) + mx + math.log(np.exp(arr - mx).sum())) / n
        D = lE - bar[k] / n
        rows.append({"k": k, "kappa": k / n, "logE_over_n": lE,
                     "Hq": bar[k] / n, "D": D, "nD": n * D,
                     "trunc_resid": float(arr[-1] - mx)})
        print("  %2d  %.4f   %+.6f      %+.6f    %+.5f   %+.3f   %+.1e"
              % (k, k / n, lE, bar[k] / n, D, n * D, arr[-1] - mx), flush=True)
    q = out("finiten", "pf_anneal_D_c%d_n%d.json" % (int(10 * c), n))
    Path(q).write_text(json.dumps({"c": c, "n": n, "seeds": S, "rows": rows},
                                  indent=1, default=float), encoding="utf-8")
    print("-> " + str(q), flush=True)


if __name__ == "__main__":
    main()
