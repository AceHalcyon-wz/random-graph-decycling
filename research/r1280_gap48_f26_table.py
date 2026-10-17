# -*- coding: utf-8 -*-
"""R1280: GAP-48 vs F26 analytic first moment -- decisive table (zero new machine).

GAP-48 (R1238c): (U)-slope  <==  max_{k<k_max} | log( N_k / E_G[N_k] ) | <= B_k,
    B_k = beta* - log( kappa_q / (theta_RS * BO_k) ),  BO_k = P[Bin(k,p)<=1].

Machine: log E[N_k] = log C(n,k) + logsumexp_e [ log N0_pf(k,e) + e log p
         + (C(k,2)-e) log(1-p) ],   p = c/n,
with N0_pf(k,e) = # pseudoforest graphs on k labelled vertices with e edges,
computed by the EGF machine of R1063 (k! [z^k] T^tau/tau! * exp(U)).

Gates: (G1) k<=7 vs exact enumeration table (R1059);
       (G2) N0_pf(k,2) = C(C(k,2),2) exactly, all k<=33.

Data: pf_lean_n{26,28,30}_c30_{0..19}.json (exact spectra, 20 seeds each).

ASCII only.  Run: python research/r1280_gap48_f26_table.py
"""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
NEG = -np.inf

EXACT = {
    1: {0: 1},
    2: {0: 1, 1: 1},
    3: {0: 1, 1: 3, 2: 3, 3: 1},
    4: {0: 1, 1: 6, 2: 15, 3: 20, 4: 15},
    5: {0: 1, 1: 10, 2: 45, 3: 120, 4: 210, 5: 222},
    6: {0: 1, 1: 15, 2: 105, 3: 455, 4: 1365, 5: 2913, 6: 3670},
    7: {0: 1, 1: 21, 2: 210, 3: 1330, 4: 5985, 5: 20139, 6: 49294, 7: 68820},
}

KMAX = 33


def conv_log(a, b):
    la, lb = len(a), len(b)
    out = np.full(la + lb - 1, NEG)
    for k in range(len(out)):
        i0 = max(0, k - lb + 1)
        i1 = min(la - 1, k)
        if i1 < i0:
            continue
        idx = np.arange(i0, i1 + 1)
        c = a[idx] + b[k - idx]
        fin = np.isfinite(c)
        if fin.any():
            cc = c[fin]
            out[k] = cc.max() + math.log(np.exp(cc - cc.max()).sum())
    return out


def unicyclic_counts(MMAX):
    u = [0] * (MMAX + 1)
    for m in range(3, MMAX + 1):
        s = 0.0
        for l in range(3, m + 1):
            s += math.comb(m, l) * math.factorial(l - 1) * l * (m ** (m - l - 1))
        u[m] = int(round(s / 2.0))
    return u


def build_lnN0(K):
    u = unicyclic_counts(K)
    tc = np.full(K + 1, NEG)
    for s in range(1, K + 1):
        tc[s] = math.log(s ** (s - 2) if s >= 3 else 1) - math.lgamma(s + 1)
    uc = np.full(K + 1, NEG)
    for m in range(3, K + 1):
        uc[m] = math.log(u[m]) - math.lgamma(m + 1)
    tc_shift = np.concatenate([np.array([NEG]), tc[1:]])
    E = np.full(K + 1, NEG)
    E[0] = 0.0
    iuc = np.full(K + 1, NEG)
    for i in range(3, K + 1):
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
        Tpow[t] = conv_log(Tpow[t - 1], tc_shift)[: K + 1] - math.log(t)
    lnN0 = {}   # lnN0[k][e], e <= k
    for k in range(1, K + 1):
        row = {}
        for e in range(0, k + 1):
            tau = k - e
            c = conv_log(Tpow[tau], E)[: K + 1]
            if k < len(c) and np.isfinite(c[k]):
                row[e] = math.lgamma(k + 1) + c[k]
        lnN0[k] = row
    return lnN0


def logE_Nk(n, c, k, lnN0):
    if k == 0:
        return 0.0
    p = c / n
    lp, lq = math.log(p), math.log(1 - p)
    terms = []
    for e, v in lnN0[k].items():
        terms.append(v + e * lp + (math.comb(k, 2) - e) * lq)
    m = max(terms)
    s = m + math.log(sum(math.exp(t - m) for t in terms))
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1) + s


def main():
    print("[build] lnN0_pf(k,e), k<=", KMAX, flush=True)
    lnN0 = build_lnN0(KMAX)
    # gate 1: exact table k<=7
    worst = 0.0
    for k in range(1, 8):
        for e, v in EXACT[k].items():
            got = math.exp(lnN0[k][e])
            worst = max(worst, abs(got - v) / max(1.0, v))
    print("[G1] k<=7 exact gate worst rel err = %.3e  -> %s"
          % (worst, "PASS" if worst < 1e-9 else "FAIL"), flush=True)
    # gate 2: e=2 identity all k>=3
    worst2 = 0.0
    for k in range(3, KMAX + 1):
        target = math.log(math.comb(math.comb(k, 2), 2))
        worst2 = max(worst2, abs(lnN0[k][2] - target))
    print("[G2] e=2 identity gate (all k) max |dlog| = %.3e -> %s"
          % (worst2, "PASS" if worst2 < 1e-6 else "FAIL"), flush=True)

    # constants (locked, by c); file patterns per (c,n) family
    CONST = {3.0: (0.1348, 0.8652, 44.0), 4.0: (0.21289, 0.78711, 23.14)}
    PAIRS = [(3.0, 26, "pf_lean_n%d_c30_%d.json"),
             (3.0, 28, "pf_lean_n%d_c30_%d.json"),
             (3.0, 30, "pf_lean_n%d_c30_%d.json"),
             (4.0, 22, "pf_entropy_exact_n%d_c40_%d.json"),
             (4.0, 24, "pf_entropy_exact_n%d_c40_%d.json")]
    rows = []
    for c, n, pat in PAIRS:
        theta_RS, kappa_q, beta_star = CONST[c]
        p = c / n
        lnE = {k: logE_Nk(n, c, k, lnN0) for k in range(0, n + 1)}
        # budget B_k
        B = {}
        for k in range(1, n + 1):
            BO = (1 - p) ** k + k * p * (1 - p) ** (k - 1)
            B[k] = beta_star - math.log(kappa_q / (theta_RS * BO))
        # load seeds
        seeds = []
        for s in range(20):
            f = ROOT / "decycling_results" / "finiten" / (pat % (n, s))
            if not f.exists():
                continue
            d = json.loads(f.read_text(encoding="utf-8"))
            seeds.append(d)
        per = []
        for d in seeds:
            Npf = d["Npf"]
            kmax = max(k for k in range(len(Npf)) if Npf[k] > 0)
            deltas = {}
            for k in range(1, len(Npf)):
                if Npf[k] > 0:
                    deltas[k] = math.log(Npf[k]) - lnE[k]
            use = {k: abs(v) / B[k] for k, v in deltas.items()}
            ktop = max(use, key=use.get)
            per.append({
                "seed": d["seed"], "k_max": kmax, "N_kmax": Npf[kmax],
                "max_abs_delta": max(abs(v) for v in deltas.values()),
                "argmax_k": max(deltas, key=lambda k: abs(deltas[k])),
                "delta_at_argmax": deltas[max(deltas, key=lambda k: abs(deltas[k]))],
                "max_usage": use[ktop], "usage_k": ktop,
                "delta_kmax": deltas.get(kmax),
                "min_delta": min(deltas.values()),
            })
        agg = {
            "c": c, "theta_RS": theta_RS, "kappa_q": kappa_q, "beta_star": beta_star,
            "n": n,
            "seeds": len(per),
            "max_abs_delta_range": [min(r["max_abs_delta"] for r in per),
                                    max(r["max_abs_delta"] for r in per)],
            "max_usage_range": [min(r["max_usage"] for r in per),
                                max(r["max_usage"] for r in per)],
            "usage_k_values": sorted(set(r["usage_k"] for r in per)),
            "delta_kmax_mean": sum(r["delta_kmax"] for r in per) / len(per),
            "budget_min": min(B.values()), "budget_at_kmax": B[max(per[0]["k_max"], 1)],
        }
        rows.append(agg)
        print("[c=%.1f n=%d] seeds=%d  max|dlog| in [%.3f, %.3f]  max usage in [%.1f%%, %.1f%%]"
              % (c, n, agg["seeds"], agg["max_abs_delta_range"][0], agg["max_abs_delta_range"][1],
                 100 * agg["max_usage_range"][0], 100 * agg["max_usage_range"][1]), flush=True)
        print("       usage argmax k =", agg["usage_k_values"],
              " budget(min)=%.2f  delta@kmax mean = %.2f" % (agg["budget_min"], agg["delta_kmax_mean"]),
              flush=True)
    out = {"round": "R1280", "date": "2026-10-07", "gates": {"G1": worst, "G2": worst2},
           "rows": rows}
    pth = ROOT / "decycling_results" / "finiten" / "r1280_gap48_f26.json"
    pth.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("->", pth, flush=True)


if __name__ == "__main__":
    main()
