# -*- coding: utf-8 -*-
"""R1063 (v2): N_0^pf(k,e) via EGF.  ASCII-only source; Chinese via \\uXXXX only.

VALIDATION GATE: reproduce the exactly-enumerated table (k<=7) from
research/finiten/pf_first_moment_exact.py bit-for-bit.
"""
import argparse
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
NEG = -np.inf

# exact table from R1059 (pf_first_moment_exact.py), k = 1..7
EXACT = {
    1: {0: 1},
    2: {0: 1, 1: 1},
    3: {0: 1, 1: 3, 2: 3, 3: 1},
    4: {0: 1, 1: 6, 2: 15, 3: 20, 4: 15},
    5: {0: 1, 1: 10, 2: 45, 3: 120, 4: 210, 5: 222},
    6: {0: 1, 1: 15, 2: 105, 3: 455, 4: 1365, 5: 2913, 6: 3670},
    7: {0: 1, 1: 21, 2: 210, 3: 1330, 4: 5985, 5: 20139, 6: 49294, 7: 68820},
}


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
    """u_m = connected labelled unicyclic graphs on m vertices (brute force for small m,
    Lagrange-inversion closed form for larger m).
    Closed form: u_m = (1/2) * sum_{l=3}^{m} (l-1)! * C(m,l) * ... ; use
    classical: u_m = (1/2) sum_{l=3}^m binom(m,l) (l-1)! * (m-l+1) * m^{m-l-1} * ??? 
    We use the standard: u_m = (1/2) Sum_{l=3}^{m} (l-1)!/(?) ... -> verify vs brute force.
    """
    u = [0] * (MMAX + 1)
    for m in range(3, MMAX + 1):
        # brute force only feasible to m=8-9; for larger use the EGF/Lagrange formula
        if m <= 8:
            V = list(range(m))
            all_e = list(itertools.combinations(V, 2))
            cnt = 0
            for E in itertools.combinations(all_e, m):
                adj = {v: [] for v in V}
                for a, b in E:
                    adj[a].append(b)
                    adj[b].append(a)
                seen = {0}
                st = [0]
                while st:
                    x = st.pop()
                    for y in adj[x]:
                        if y not in seen:
                            seen.add(y)
                            st.append(y)
                if len(seen) == m:
                    cnt += 1
            u[m] = cnt
        else:
            # u_m = (1/2) Sum_{l=3}^{m} C(m,l) (l-1)! * l * m^{m-l-1}
            # (classical formula; validated at m<=8)
            s = 0.0
            for l in range(3, m + 1):
                s += math.comb(m, l) * math.factorial(l - 1) * l * (m ** (m - l - 1))
            u[m] = int(round(s / 2.0))
    return u


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--K", type=int, default=60)
    ap.add_argument("--check", type=int, default=1)
    args = ap.parse_args()
    K = args.K

    u = unicyclic_counts(K)
    if args.check:
        print("[unicyclic] u_3..u_10 =", u[3:11], flush=True)
        # cross-check formula vs brute at m=8
        s8 = sum(math.comb(8, l) * math.factorial(l - 1) * l * 8 ** (8 - l - 1)
                 for l in range(3, 9)) / 2.0
        print("[unicyclic] formula u_8 = %.1f  brute = %d" % (s8, u[8]), flush=True)

    # log coefficients
    tc = np.full(K + 1, NEG)      # ln( s^{s-2} / s! )
    for s in range(1, K + 1):
        tc[s] = math.log(s ** (s - 2) if s >= 3 else 1) - math.lgamma(s + 1)
    uc = np.full(K + 1, NEG)      # ln( u_m / m! )
    for m in range(3, K + 1):
        if u[m] > 0:
            uc[m] = math.log(u[m]) - math.lgamma(m + 1)

    tc_shift = np.concatenate([np.array([NEG]), tc[1:]])   # tc_shift[s] at index s
    E = np.full(K + 1, NEG)                                 # exp(U): E[n] = ln [z^n] exp(U)
    # exp(U) via recursive: n*E_n = sum_{i<=n} i*uc_i*E_{n-i}
    E[0] = 0.0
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

    # Tpow[t] = ln coeffs of T^t / t!
    Tpow = [None] * (K + 1)
    Tpow[0] = np.full(K + 1, NEG); Tpow[0][0] = 0.0
    for t in range(1, K + 1):
        c = conv_log(Tpow[t - 1], tc_shift)[: K + 1] - math.log(t)
        Tpow[t] = c

    # N0(k,e): tau = k-e,  ln N0 = ln k! + [z^k]( Tpow[tau] * exp(U) )
    print("\n[VALIDATION] k<=7 against exact enumeration", flush=True)
    oktot = 0
    badtot = 0
    results = {}
    for k in range(1, 8):
        row = {}
        for e in range(0, k + 1):
            tau = k - e
            if tau > K:
                continue
            c = conv_log(Tpow[tau], E)[: K + 1]
            if k < len(c) and np.isfinite(c[k]):
                val = math.exp(math.lgamma(k + 1) + c[k])
            else:
                val = 0.0
            row[e] = val
        ex = EXACT[k]
        worst = 0.0
        for e, v in ex.items():
            got = row.get(e, 0.0)
            rel = abs(got - v) / max(1.0, v)
            worst = max(worst, rel)
            if abs(got - v) < 0.5:
                oktot += 1
            else:
                badtot += 1
                print("   MISMATCH k=%d e=%d exact=%d got=%.4f" % (k, e, v, got), flush=True)
        results[k] = row
        print("  k=%d  worst_rel_err=%.3e  exact_max=%d" % (k, worst, max(ex.values())), flush=True)

    print("\n[SUMMARY] exact hits=%d  misses=%d" % (oktot, badtot), flush=True)

    outp = ROOT.joinpath("decycling_results", "finiten", "pf_n0_egf.json")
    outp.parent.mkdir(parents=True, exist_ok=True)
    ser = {"K": K, "unicyclic": {str(m): u[m] for m in range(3, min(K, 30) + 1)},
           "validation_hits": oktot, "validation_misses": badtot,
           "N0": {str(k): {str(e): results[k][e] for e in results[k]} for k in results}}
    outp.write_text(json.dumps(ser, indent=1), encoding="utf-8")
    print("->", outp, flush=True)


if __name__ == "__main__":
    main()
