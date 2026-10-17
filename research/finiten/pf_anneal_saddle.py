# -*- coding: utf-8 -*-
"""R1065: annealed (first-moment) rate function from the N0_pf EGF machine.

Claims under test (F26 -> (U) route):
 (C1) the saddle of log E[N_k] sits at e = k - tau with tau = O(1)  ("needle sums")
 (C2) (1/n) log E[N_{kappa n}] -> A(kappa) := H(kappa) - c kappa^2/2
      + kappa log(c kappa) + 1/(2c)      [ = theorem B rate, independent derivation ]
 (C3) A(kappa_q) reproduces the R988 annealed-quenched rate gap (c=3: 0.26428)
 (C4) margin table: m(c) = beta*(c) / |A'(kappa_q)|

ASCII-only source (D-79); all output through decycling.paths.out (D-56).
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out          # noqa: E402

NEG = -np.inf

# ---- locked constants (source: 随机图去环数.md 0.1/0.2; do NOT recompute silently) ----
THETA_RS = {3.0: 0.13480, 4.0: 0.21289, 6.0: 0.33452, 8.0: 0.41882, 10.0: 0.48370}
BETA_STAR = {3.0: 44.0, 4.0: 23.14, 6.0: 15.97, 8.0: 16.53, 10.0: 12.97}
BETA_STAR_NOTE = {3.0: "degenerate (s(44)~0, R1046)"}
# locked ladder at c=3 (0.1): Psi, 1-alpha_m, 1-alpha_d(G), 1-alpha_d(2core)
LADDER_C3 = {"Psi": 0.1125, "1-a_m": None, "1-a_d(G)": 0.124160,
             "1-a_d(2core)": 0.126747}


def ln_unicyclic(m):
    """ln u_m, u_m = (1/2) Sum_{l=3}^{m} C(m,l)(l-1)! l m^{m-l-1} (log space)."""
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
    """E[n] = ln [z^n] exp(U),  U = sum_m u_m z^m/m!  (unicyclic components)."""
    tc = np.full(K + 1, NEG)
    for s in range(1, K + 1):
        tc[s] = math.log(s ** (s - 2) if s >= 3 else 1) - math.lgamma(s + 1)
    uc = np.full(K + 1, NEG)
    for m in range(3, K + 1):
        lum = ln_unicyclic(m)
        if np.isfinite(lum):
            uc[m] = lum - math.lgamma(m + 1)
    iuc = np.full(K + 1, NEG)
    for i in range(3, K + 1):
        if np.isfinite(uc[i]):
            iuc[i] = uc[i] + math.log(i)
    E = np.full(K + 1, NEG)
    E[0] = 0.0
    for n in range(1, K + 1):
        cand = iuc[1:n + 1] + E[n - 1::-1][:n]
        fin = np.isfinite(cand)
        if fin.any():
            c = cand[fin]
            E[n] = c.max() + math.log(np.exp(c - c.max()).sum()) - math.log(n)
    return tc, E


def build_tpow(tc, K, TMAX):
    """Tpow[tau][i] = ln [z^i] T^{tau}/tau!,  T = sum_s s^{s-2} z^s / s!."""
    tc_shift = np.concatenate([np.array([NEG]), tc[1:]])
    Tp = [np.full(K + 1, NEG)]
    Tp[0][0] = 0.0
    for t in range(1, TMAX + 1):
        prev = Tp[t - 1]
        cur = np.full(K + 1, NEG)
        for i in range(K + 1):
            lo = 0
            hi = min(i, K)
            idx = np.arange(lo, hi + 1)
            c = prev[idx] + tc_shift[i - idx]
            fin = np.isfinite(c)
            if fin.any():
                cc = c[fin]
                cur[i] = cc.max() + math.log(np.exp(cc - cc.max()).sum())
        Tp.append(cur - math.log(t))
    return Tp


def needle(k, tau, Tp, E):
    """ln N_pf(k, e=k-tau) = ln k! + lnsum_i Tpow[tau][i] * E[k-i]."""
    if tau >= len(Tp) or k > len(E) - 1:
        return NEG
    i = np.arange(0, k + 1)
    c = Tp[tau][i] + E[k - i]
    fin = np.isfinite(c)
    if not fin.any():
        return NEG
    cc = c[fin]
    return math.lgamma(k + 1) + cc.max() + math.log(np.exp(cc - cc.max()).sum())


def H(x):
    if x <= 0 or x >= 1:
        return 0.0
    return -x * math.log(x) - (1 - x) * math.log(1 - x)


def A_rate(kappa, c):
    """claimed annealed rate A(kappa) = H - c k^2/2 + k log(c k) + 1/(2c)."""
    return H(kappa) - c * kappa ** 2 / 2 + kappa * math.log(c * kappa) + 1.0 / (2 * c)


def dA(kappa, c):
    return math.log(c * (1 - kappa)) - c * kappa + 1.0


def root_A(c, lo=None, hi=0.999999):
    lo = lo if lo is not None else max(1.0 / c, 1e-6) + 1e-9
    if A_rate(lo, c) < 0:
        return None
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if A_rate(mid, c) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 1200
    TMAX = 40
    print("[build] K=%d TMAX=%d" % (K, TMAX), flush=True)
    tc, E = build(K)
    Tp = build_tpow(tc, K, TMAX)
    print("[build] done.", flush=True)

    # gate: reproduce N0(7,5) = 20139 exactly (tau = 2)
    g7 = needle(7, 2, Tp, E)
    print("[gate] N0pf(7,5)=%.3f  (exact 20139)" % math.exp(g7), flush=True)
    print("[gate] N0pf(6,5)=%.3f  (exact 2913)" % math.exp(needle(6, 1, Tp, E)), flush=True)

    ks = [50, 100, 200, 400, 800]
    res = {"K": K, "gate": {"N0pf_7_5": math.exp(g7)}, "needle": {}, "anneal": {},
           "closed": {}, "margin": {}}

    print("\n--- C1: needle sums ln N_pf(k, k-tau) : is the max at tau = O(1)? ---", flush=True)
    for k in ks:
        row = {}
        for tau in range(0, min(TMAX, k) + 1):
            v = needle(k, tau, Tp, E)
            if np.isfinite(v):
                row[tau] = v
        arr = np.array([row[t] for t in sorted(row)])
        taus = sorted(row)
        jm = int(np.argmax(arr))
        print(" k=%4d  argmax_tau=%2d  lnN_max=%.3f  lnN(k,k-40)-lnN_max=%.3f"
              % (k, taus[jm], arr[jm], row[taus[-1]] - arr[jm]), flush=True)
        res["needle"][str(k)] = {str(t): row[t] for t in taus}

    print("\n--- C2: F_ann(kappa) vs A(kappa)   [p=c/n, n=k/kappa] ---", flush=True)
    print("  c   kappa      n     F_ann(tau<=40)      A(kappa)     diff", flush=True)
    for c in (3.0, 4.0, 6.0):
        for k in (200, 400, 800):
            for kappa in (0.75, 0.80, 0.85, 0.90):
                if kappa * k < 1:
                    continue
                n = int(round(k / kappa))
                p = c / n
                lg = []
                for tau in range(0, min(TMAX, k) + 1):
                    v = needle(k, tau, Tp, E)
                    if np.isfinite(v):
                        lg.append(v + (k - tau) * math.log(p)
                                  + (math.comb(k, 2) - (k - tau)) * math.log1p(-p))
                a = np.array(lg)
                if not np.isfinite(a).any():
                    continue
                mx = a.max()
                lS = mx + math.log(np.exp(a - mx).sum())
                F = (math.log(math.comb(n, k)) + lS) / n
                print("  %.0f  %.3f  %6d   %+.6f   %+.6f   %+.2e"
                      % (c, kappa, n, F, A_rate(kappa, c), F - A_rate(kappa, c)), flush=True)
                res["anneal"].setdefault("%.1f" % c, {})["%.3f_%d" % (kappa, k)] = \
                    {"n": n, "F_ann": F, "A": A_rate(kappa, c), "diff": F - A_rate(kappa, c)}

    print("\n--- C3/C4: closed form checks + margin table ---", flush=True)
    for c in sorted(THETA_RS):
        kq = 1.0 - THETA_RS[c]
        Aq = A_rate(kq, c)
        dq = dA(kq, c)
        m = BETA_STAR[c] / abs(dq)
        r = root_A(c)
        print(" c=%4.1f  kappa_q=%.5f  A(kappa_q)=%.5f  A'(kappa_q)=%+.4f  beta*=%.2f"
              "  margin=%.2fx  root_A=%.5f  1-root=%.5f"
              % (c, kq, Aq, dq, BETA_STAR[c], m, r if r else float("nan"),
                 (1 - r) if r else float("nan")), flush=True)
        res["closed"][str(c)] = {"kappa_q": kq, "A_at_kappa_q": Aq, "dA_at_kappa_q": dq,
                                 "beta_star": BETA_STAR[c], "margin": m,
                                 "root_A": r, "one_minus_root": (1 - r) if r else None}
        if c in BETA_STAR_NOTE:
            res["closed"][str(c)]["beta_star_note"] = BETA_STAR_NOTE[c]
    res["ladder_c3"] = LADDER_C3
    res["R988_target"] = 0.26428
    print(" [R988 check] A(kappa_q) at c=3 vs 0.26428: %.6f" % res["closed"]["3.0"]["A_at_kappa_q"],
          flush=True)

    outp = out("finiten", "pf_anneal_saddle.json")
    Path(outp).write_text(json.dumps(res, indent=0, default=float), encoding="utf-8")
    print("-> " + str(outp), flush=True)


if __name__ == "__main__":
    main()
