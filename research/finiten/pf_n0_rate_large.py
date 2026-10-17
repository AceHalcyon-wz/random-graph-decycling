# -*- coding: utf-8 -*-
"""R1064: large-k rate function g(xi)=lim (1/k) ln N_0^pf(k,xi k)  [fast conv]."""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
NEG = -np.inf


def conv_log_fast(a, b, K):
    la, lb = min(len(a), K + 1), min(len(b), K + 1)
    A = np.ascontiguousarray(a[:la]); B = np.ascontiguousarray(b[:lb])
    out = np.full(K + 1, NEG)
    for k in range(min(K + 1, la + lb - 1)):
        i0 = max(0, k - lb + 1); i1 = min(la - 1, k)
        idx = np.arange(i0, i1 + 1)
        c = A[idx] + B[k - idx]
        fin = np.isfinite(c)
        if fin.any():
            cc = c[fin]
            out[k] = cc.max() + math.log(np.exp(cc - cc.max()).sum())
    return out


def ln_unicyclic(m):
    """ln u_m, u_m = (1/2) Sum_l C(m,l)(l-1)! l m^{m-l-1}, computed in log space."""
    if m < 3:
        return NEG
    terms = []
    for l in range(3, m + 1):
        t = (math.lgamma(m + 1) - math.lgamma(l + 1) - math.lgamma(m - l + 1)
             + math.lgamma(l) + math.log(l) + (m - l - 1) * math.log(m))
        terms.append(t)
    if not terms:
        return NEG
    a = np.array(terms)
    return float(a.max() + math.log(np.exp(a - a.max()).sum()) - math.log(2.0))


def build(K):
    tc = np.full(K + 1, NEG)
    for s in range(1, K + 1):
        tc[s] = math.log(s ** (s - 2) if s >= 3 else 1) - math.lgamma(s + 1)
    uc = np.full(K + 1, NEG)
    for m in range(3, K + 1):
        lum = ln_unicyclic(m)
        if np.isfinite(lum):
            uc[m] = lum - math.lgamma(m + 1)
    tc_shift = np.concatenate([np.array([NEG]), tc[1:]])
    E = np.full(K + 1, NEG); E[0] = 0.0
    iuc = np.full(K + 1, NEG)
    for i in range(3, K + 1):
        if np.isfinite(uc[i]):
            iuc[i] = uc[i] + math.log(i)
    for n in range(1, K + 1):
        cand = iuc[1:n + 1] + E[n - 1::-1][:n]
        fin = np.isfinite(cand)
        if fin.any():
            c = cand[fin]
            E[n] = c.max() + math.log(np.exp(c - c.max()).sum()) - math.log(n)
    Tpow = [None] * (K + 1)
    Tpow[0] = np.full(K + 1, NEG); Tpow[0][0] = 0.0
    for t in range(1, K + 1):
        Tpow[t] = conv_log_fast(Tpow[t - 1], tc_shift, K) - math.log(t)
    return Tpow, E


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--K", type=int, default=400)
    ap.add_argument("--ks", default="50,100,150,200,300,400")
    ap.add_argument("--recon", type=int, default=1)
    args = ap.parse_args()
    K = args.K
    ks = [int(x) for x in args.ks.split(",")]

    print("building K=%d ..." % K, flush=True)
    Tpow, E = build(K)
    print("built.  [gate] rebuilt N0(7,5) vs exact 20139:", flush=True)
    c = conv_log_fast(Tpow[2], E, K)
    print("   lnN0(7,5)=%.6f -> N0=%.3f  (exact 20139)"
          % (math.lgamma(8) + c[7], math.exp(math.lgamma(8) + c[7])), flush=True)

    lkfact = np.array([math.lgamma(k + 1) for k in range(K + 1)])
    out = {"K": K, "rows": []}
    for k in ks:
        if k > K:
            continue
        xs, gs = [], []
        for e in range(0, k + 1):
            tau = k - e
            c = conv_log_fast(Tpow[tau], E, K)
            if k < len(c) and np.isfinite(c[k]):
                xs.append(e / k); gs.append((lkfact[k] + c[k]) / k)
        out["rows"].append({"k": k, "xi": xs, "g": gs})
        a = np.array(gs)
        jm = int(np.argmax(a))
        print("k=%4d peak g=%.4f@xi=%.3f | g(xi=0.1)=%.4f g(0.3)=%.4f g(0.5)=%.4f g(0.7)=%.4f"
              % (k, a[jm], xs[jm], np.interp(0.1, xs, gs), np.interp(0.3, xs, gs),
                 np.interp(0.5, xs, gs), np.interp(0.7, xs, gs)), flush=True)

    outp = ROOT / "decycling_results" / "finiten" / "pf_n0_rate_large.json"
    outp.write_text(json.dumps(out, indent=0, default=float), encoding="utf-8")
    print("->", outp, flush=True)


if __name__ == "__main__":
    main()
