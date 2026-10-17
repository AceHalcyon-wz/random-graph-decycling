# -*- coding: utf-8 -*-
"""R1071: exact-in-k verification of the annealed rate A(kappa) and of the
saddle prediction tau* = k - e* = n/(2c)   (no saddle approximation, no grid).

    log S(k) = logsumexp_{tau=0..TMAX} [ log N0_pf(k, k-tau)
                                        + (k-tau) log p + (C(k,2)-k+tau) log(1-p) ]
    F_ann(kappa) = [ log C(n,k) + log S(k) ] / n,   n = k/kappa,  p = lambda/k, lambda = c*kappa.

Per D-80 this script REPORTS the truncation residual v[TMAX] - max_tau v[tau] and the
argmax tau* (to be compared with n/(2c)).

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

NEG = -np.inf


def ln_unicyclic(m):
    if m < 3:
        return NEG
    l = np.arange(3, m + 1)
    t = (math.lgamma(m + 1) - np.array([math.lgamma(int(x) + 1) for x in l])
         - np.array([math.lgamma(m - int(x) + 1) for x in l])
         + np.array([math.lgamma(int(x)) for x in l])
         + np.log(l) + (m - l - 1) * math.log(m))
    mx = t.max()
    return float(mx + math.log(np.exp(t - mx).sum()) - math.log(2.0))


def build(K):
    tc = np.full(K + 1, NEG)
    for s in range(1, K + 1):
        tc[s] = math.log(s ** (s - 2) if s >= 3 else 1) - math.lgamma(s + 1)
    E = np.full(K + 1, NEG)
    E[0] = 0.0
    iuc = np.full(K + 1, NEG)
    for i in range(3, K + 1):
        lum = ln_unicyclic(i)
        if np.isfinite(lum):
            iuc[i] = lum - math.lgamma(i + 1) + math.log(i)
    for n in range(1, K + 1):
        cand = iuc[1:n + 1] + E[n - 1::-1][:n]
        fin = np.isfinite(cand)
        if fin.any():
            c = cand[fin]
            E[n] = c.max() + math.log(np.exp(c - c.max()).sum()) - math.log(n)
    tc_shift = np.concatenate([np.array([NEG]), tc[1:]])
    return tc_shift, E


def ln_Npf(k, tau, Tp, E):
    """ln N0_pf(k, k-tau) = ln k! + ln sum_i Tpow[tau][i] E[k-i]."""
    i = np.arange(0, k + 1)
    c = Tp[tau][i] + E[k - i]
    fin = np.isfinite(c)
    if not fin.any():
        return NEG
    cc = c[fin]
    return math.lgamma(k + 1) + cc.max() + math.log(np.exp(cc - cc.max()).sum())


def H(x):
    return -x * math.log(x) - (1 - x) * math.log(1 - x) if 0 < x < 1 else 0.0


def A_rate(kappa, c):
    return H(kappa) - c * kappa ** 2 / 2 + kappa * math.log(c * kappa) + 1.0 / (2 * c)


def main():
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 800
    TMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 420
    ks = [int(x) for x in (sys.argv[3] if len(sys.argv) > 3 else "200,400,800").split(",")]
    tcs, E = build(K)
    print("[build] K=%d E[%d]=%.3f" % (K, K, E[K]), flush=True)
    # Tpow up to TMAX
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
        if t % 100 == 0:
            print("  Tpow[%d] built" % t, flush=True)

    res = {"K": K, "TMAX": TMAX, "rows": []}
    print("\n  k  kappa   tau*_obs  n/(2c)   trunc_resid   F_ann      A(kappa)   diff", flush=True)
    for c in (3.0, 4.0):
        for k in ks:
            for kappa in (0.80, 0.85, 0.90):
                n = int(round(k / kappa))
                lam = c * kappa
                p = lam / k
                lq = math.log1p(-p)
                lp = math.log(p)
                v = []
                for tau in range(0, min(TMAX, k) + 1):
                    lN = ln_Npf(k, tau, Tp, E)
                    if np.isfinite(lN):
                        v.append((tau, lN + (k - tau) * lp + (math.comb(k, 2) - k + tau) * lq))
                a = np.array([x[1] for x in v])
                j = int(np.argmax(a))
                mx = a[j]
                lS = mx + math.log(np.exp(a - mx).sum())
                F = (math.log(math.comb(n, k)) + lS) / n
                res["rows"].append({"c": c, "k": k, "kappa": kappa, "n": n,
                                    "tau_star": v[j][0], "tau_pred": n / (2 * c),
                                    "trunc_resid": float(a[-1] - mx), "F_ann": F,
                                    "A": A_rate(kappa, c), "diff": F - A_rate(kappa, c)})
                print(" %4d  %.2f   %4d    %7.1f   %+.2e     %+.6f   %+.6f   %+.2e"
                      % (k, kappa, v[j][0], n / (2 * c), a[-1] - mx, F,
                         A_rate(kappa, c), F - A_rate(kappa, c)), flush=True)
    p = out("finiten", "pf_anneal_exact.json")
    Path(p).write_text(json.dumps(res, indent=0, default=float), encoding="utf-8")
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
