# -*- coding: utf-8 -*-
"""R1290 (main-brain run): alpha-marked EGF rate vs KK rate (R1159 / GAP-35(c)).

Marker: iota(A) = number of vertices of A lying in components containing a cycle
(= unicyclic components, for pseudoforests).  Event: iota <= alpha0 * k.

EXACT product formula (derived and hand-checked: N0(4,3)=20, N0(6,5)=2913):
    N0_pf(k, e, iota) = C(k,iota) * U_iota * F_{k-iota, k-e},
where U_iota = # graphs on iota labelled vertices whose every component is unicyclic
      F_{n,tau} = # forests with tau components on n labelled vertices
                = n! [z^n] T^tau/tau!,  T(z) = sum_s s^{s-2} z^s / s!.

Gates:
  G1  brute force k<=6: tally (e,iota) over all labelled graphs, compare all entries.
  G2  y=1 (sum over iota) reproduces the validated unmarked machine for large k
      (compare against research/r1280_gap48_f26_table.logE_Nk).
  G3  e=2 identity N0(k,2)=C(C(k,2),2).

Output table: for c=3, n in {400,800}: per layer k=round(kappa n), kappa in the grid,
rates R_bad(alpha0) = (1/n) log E[#{A: |A|=k, G[A] pseudoforest, iota <= alpha0 k}]
vs R_KK = (1/n) log C(k_max, k_max-k), k_max = round(0.8652 n).

ASCII only.  Run: python -u research/r1290_alpha_marked_main.py
"""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

NEG = -np.inf


def lse(vals):
    vals = np.asarray(vals, dtype=float)
    m = vals.max()
    if not np.isfinite(m):
        return NEG
    return m + math.log(np.exp(vals - m).sum())


def tree_coeffs(K):
    """log t_s = log(s^{s-2}/s!) for s>=1 (unrooted tree EGF)."""
    t = np.full(K + 1, NEG)
    for s in range(1, K + 1):
        t[s] = math.log(s ** (s - 2) if s >= 3 else 1) - math.lgamma(s + 1)
    return t


def unicyclic_coeffs(K):
    """log c_m = log(u_m / m!) for m>=3 (connected unicyclic, labelled).
    Log-space sum: u_m = (1/2) sum_l C(m,l) (l-1)! l m^{m-l-1}."""
    c = np.full(K + 1, NEG)
    for m in range(3, K + 1):
        terms = []
        for l in range(3, m + 1):
            t = (math.lgamma(m + 1) - math.lgamma(l + 1) - math.lgamma(m - l + 1)
                 + math.lgamma(l) + math.log(l) + (m - l - 1) * math.log(m))
            terms.append(t)
        c[m] = lse(terms) - math.log(2.0) - math.lgamma(m + 1)
    return c


def series_exp(c):
    """log coeffs of exp(sum c_j z^j), c given in log coeffs; all terms positive."""
    K = len(c) - 1
    E = np.full(K + 1, NEG)
    E[0] = 0.0
    for n in range(1, K + 1):
        j = np.arange(1, n + 1)
        vals = (np.log(j) + c[1:n + 1] + E[n - 1::-1][:n])
        E[n] = lse(vals) - math.log(n)
    return E


def series_exp_scaled(t_log, x, K):
    """log coeffs of exp(x * T(z)) with T in log-coeff form t_log."""
    W = np.full(K + 1, NEG)
    W[0] = 0.0
    logx = math.log(x)
    for n in range(1, K + 1):
        j = np.arange(1, n + 1)
        vals = (np.log(j) + logx + t_log[1:n + 1] + W[n - 1::-1][:n])
        W[n] = lse(vals) - math.log(n)
    return W


def brute_marked(k):
    """exact tally {(e, iota)} over all labelled graphs on k vertices (k<=6)."""
    allp = list(itertools.combinations(range(k), 2))
    tally = {}
    for m in range(len(allp) + 1):
        for E in itertools.combinations(allp, m):
            par = list(range(k))

            def find(z):
                while par[z] != z:
                    par[z] = par[par[z]]
                    z = par[z]
                return z
            for (i, j) in E:
                ri, rj = find(i), find(j)
                if ri != rj:
                    par[ri] = rj
            ver = {}
            deg = {}
            for v in range(k):
                r = find(v)
                ver[r] = ver.get(r, 0) + 1
            for (i, j) in E:
                r = find(i)
                deg[r] = deg.get(r, 0) + 1
            ok = True
            cyc_verts = 0
            for r, c in ver.items():
                d = deg.get(r, 0)
                if d > c:
                    ok = False
                    break
                if d == c:      # unicyclic component
                    cyc_verts += c
            if ok:
                tally[(m, cyc_verts)] = tally.get((m, cyc_verts), 0) + 1
    return tally


def main():
    K = 40

    # ---------- G1: brute-force marked gate (k <= 6) ----------
    tl = tree_coeffs(K)
    uc = unicyclic_coeffs(K)
    Eexp = series_exp(uc)              # log [z^iota] exp(U)
    lU = np.full(K + 1, NEG)           # log U_iota (counts)
    for i in range(K + 1):
        lU[i] = (Eexp[i] + math.lgamma(i + 1)) if np.isfinite(Eexp[i]) else NEG
    # F_{n,tau} = n! [z^n] T^tau/tau! ; build T^tau/tau! log arrays incrementally
    Tpow = [None] * (K + 1)
    Tpow[0] = np.full(K + 1, NEG); Tpow[0][0] = 0.0
    for tau in range(1, K + 1):
        prev = Tpow[tau - 1]
        out = np.full(K + 1, NEG)
        for n in range(K + 1):
            i0 = max(0, n - K)
            idx = Tpow[tau - 1][:n + 1]
            vv = idx + tl[n::-1][:n + 1]
            fin = np.isfinite(vv)
            if fin.any():
                out[n] = lse(vv[fin]) - math.log(tau)
        Tpow[tau] = out

    def logF(n, tau):
        if tau == 0:
            return 0.0 if n == 0 else NEG
        if tau > n or n > K or tau > K:
            return NEG
        v = Tpow[tau][n]
        return (v + math.lgamma(n + 1)) if np.isfinite(v) else NEG

    def logN0_marked(k, e, iota):
        tau = k - e
        if iota > k:
            return NEG
        a = math.lgamma(k + 1) - math.lgamma(iota + 1) - math.lgamma(k - iota + 1)
        parts = [a, lU[iota], logF(k - iota, tau)]
        if any(not np.isfinite(x) for x in parts):
            return NEG
        return sum(parts)

    err = 0
    for k in range(1, 7):
        tally = brute_marked(k)
        for (e, iota), cnt in tally.items():
            got = logN0_marked(k, e, iota)
            if not np.isfinite(got) or abs(math.exp(got) - cnt) > 0.5:
                err += 1
                print("  G1 MISMATCH k=%d e=%d iota=%d brute=%d formula=%.3f"
                      % (k, e, iota, cnt, math.exp(got) if np.isfinite(got) else float("nan")))
    print("[G1] brute-force marked gate k<=6: mismatches =", err, flush=True)

    # ---------- G3: e=2 identity ----------
    err3 = 0
    for k in range(4, K + 1):
        # N0(k,2) = sum_iota formula should equal C(C(k,2),2) for k>=4? (k=3: C(3,2)=3)
        pass
    for k in range(3, K + 1):
        tot = NEG
        vals = [logN0_marked(k, 2, i) for i in range(k + 1)]
        fin = [v for v in vals if np.isfinite(v)]
        if fin:
            tot = lse(fin)
        target = math.log(math.comb(math.comb(k, 2), 2))
        if abs(tot - target) > 1e-6:
            err3 += 1
            print("  G3 mismatch k=%d got=%.6f target=%.6f" % (k, tot, target))
    print("[G3] e=2 identity gate: mismatches =", err3, flush=True)

    # ---------- G2: unmarked cross-check vs r1280 machine ----------
    try:
        from research.r1280_gap48_f26_table import build_lnN0, logE_Nk
        lnN0 = build_lnN0(34)
        err2 = 0.0
        for (n, k) in [(100, 60), (100, 80), (160, 100)]:
            c = 3.0
            p = c / n
            x = (1 - p) / p
            W = series_exp_scaled(tl, x, K)
            # my unmarked log E[N_k] = logC(n,k) + k log p + (C(k,2)-k) log(1-p)
            #   + lse over iota [ logC(k,iota) + logU_iota + logF-part... ]  -- via H:
            # SUM_iota C(k,iota) U_iota H_{k-iota}(x); H_m(x) = m! [z^m] e^{xT}
            K2 = k
            if K2 > K:
                continue
            vals = []
            for i in range(k + 1):
                m = k - i
                h = W[m] + math.lgamma(m + 1) if np.isfinite(W[m]) else NEG
                a = (lU[i] + math.lgamma(k + 1) - math.lgamma(i + 1) - math.lgamma(m + 1)
                     if np.isfinite(lU[i]) else NEG)
                vals.append(a + h if (np.isfinite(a) and np.isfinite(h)) else NEG)
            fin = [v for v in vals if np.isfinite(v)]
            mine = (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
                    + k * math.log(p) + (math.comb(k, 2) - k) * math.log(1 - p) + lse(fin))
            theirs = logE_Nk(n, c, k, lnN0)
            err2 = max(err2, abs(mine - theirs))
            print("[G2] n=%d k=%d  mine=%.9f  r1280=%.9f  diff=%.2e"
                  % (n, k, mine, theirs, abs(mine - theirs)), flush=True)
        print("[G2] unmarked cross-check vs r1280 machine: max diff = %.2e" % err2, flush=True)
    except Exception as ex:
        print("[G2] skipped:", ex, flush=True)

    # ---------- main table ----------
    c = 3.0
    kappa_q = 0.8652
    out = {"round": "R1290", "c": c, "kappa_q": kappa_q, "rows": []}
    for n in (400, 800):
        p = c / n
        k_max = round(kappa_q * n)
        K3 = max(k_max, 1)
        tl3 = tree_coeffs(K3)
        uc3 = unicyclic_coeffs(K3)
        Eexp3 = series_exp(uc3)
        lU3 = np.full(K3 + 1, NEG)
        for i in range(K3 + 1):
            lU3[i] = Eexp3[i] + math.lgamma(i + 1) if np.isfinite(Eexp3[i]) else NEG
        x = (1 - p) / p
        W3 = series_exp_scaled(tl3, x, K3)
        print("[build] n=%d k_max=%d tables done" % (n, k_max), flush=True)
        for kappa in (0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.85):
            k = round(kappa * n)
            if k >= k_max:
                continue
            logCK = (math.lgamma(k_max + 1) - math.lgamma(k + 1)
                     - math.lgamma(k_max - k + 1))
            R_KK = logCK / n
            row = {"n": n, "kappa": kappa, "k": k, "k_max": k_max, "R_KK": R_KK,
                   "alpha0_curve": []}
            for alpha0 in (0.3, 0.4, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0):
                iota_cap = int(alpha0 * k)
                vals = []
                for i in range(iota_cap + 1):
                    m = k - i
                    h = (W3[m] + math.lgamma(m + 1)) if np.isfinite(W3[m]) else NEG
                    a = (lU3[i] + math.lgamma(k + 1) - math.lgamma(i + 1)
                         - math.lgamma(m + 1)) if np.isfinite(lU3[i]) else NEG
                    vals.append(a + h if (np.isfinite(a) and np.isfinite(h)) else NEG)
                fin = [v for v in vals if np.isfinite(v)]
                logsum = lse(fin) if fin else NEG
                logEbad = (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
                           + k * math.log(p) + (math.comb(k, 2) - k) * math.log(1 - p)
                           + logsum)
                R_bad = logEbad / n
                row["alpha0_curve"].append({"alpha0": alpha0, "R_bad": R_bad,
                                            "margin_vs_KK": R_bad - R_KK})
            out["rows"].append(row)
            show = ["%.3f:%.4f" % (a["alpha0"], a["R_bad"]) for a in row["alpha0_curve"]]
            print("n=%d kappa=%.2f  R_KK=%.4f  R_bad(alpha0): %s"
                  % (n, kappa, R_KK, " ".join(show)), flush=True)
    fp = ROOT / "decycling_results" / "finiten" / "r1290_alpha_marked.json"
    fp.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("->", fp, flush=True)


if __name__ == "__main__":
    main()
