# -*- coding: utf-8 -*-
"""R1301: large-scale sign tests for the K_{4,m}+e0 certificate chain.

Objects (all with distinguished edge e0=(0,2), terminals a,b = 1,3):
  X(N_m, e0):  N_m = K_{4,m}+e0 (vertices {0..3} + m hubs). X<0 for m>=2.
  rho_m = X(N_{m+1}) / [ (1+a0+a2)^2 (1+a1+a3)^2 * X(N_m) ]
        (merge step: one full hub z ~ {0,1,2,3} vs two half hubs)
  Star law (R1295-A) restricted to N_m bases: partial hub T subset {0,1,2,3}
  must preserve sign(X).

Machines: 30-state transfer system (r1293). numpy float screening over many
random/adversarial weight sets; exact Fraction recomputation on the extremal
samples (float used only for screening -- D-121).

Gates:
  g0  transfer vs brute force (m<=4, integer weights)  [re-run, same as R1293 G1]
  g1  rho-scan: float min-ratio tracking + exact confirm; counts sign flips.
  g2  partial-hub sign scan on N_m (m=2..8) for all T, several weight families.

Landed: finiten/r1301_rho_scale.json
"""
import itertools
import json
import random
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import (  # noqa: E402
    PARTS, SUBSETS4, initial2, apply_hub2 as apply_hub2_frac, extract_X2,
    st2, merge_blocks, canon, transfer_X_noF, brute_X_noF,
)

# ---- numpy tables for the 30-state machine ---------------------------------
NP = len(PARTS)  # 15
LEGAL = np.zeros((16, NP), dtype=bool)   # subset index -> legal per partition
TGT = np.zeros((16, NP), dtype=int)      # subset index -> target partition idx
for si, S in enumerate(SUBSETS4):
    for pi_idx, pi in enumerate(PARTS):
        bs = [pi[i] for i in S]
        LEGAL[si, pi_idx] = (len(set(bs)) == len(bs))
        TGT[si, pi_idx] = PARTS.index(merge_blocks(pi, S))
TGT_ST = TGT * 2  # state index = part*2 + eps (eps unchanged by hub)


def apply_hub_np(v, xs):
    """v: array(30). xs: sequence of 4 weights. Returns array(30)."""
    v = np.asarray(v, dtype=float)
    nv = np.zeros(30)
    for si, S in enumerate(SUBSETS4):
        w = 1.0
        for i in S:
            w *= xs[i]
        col = np.where(LEGAL[si], v[::2], 0.0)  # (15,) mass per partition
        np.add.at(nv, TGT_ST[si], w * col)
        # eps=1 slots handled by same target +1
        col1 = np.where(LEGAL[si], v[1::2], 0.0)
        np.add.at(nv, TGT_ST[si] + 1, w * col1)
    return nv


def extract_np(v):
    A1 = B0 = A0 = B1 = 0.0
    for idx in range(30):
        if v[idx] == 0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        conn = (pi[1] == pi[3])
        if eps:
            if conn: B1 += v[idx]
            else: A1 += v[idx]
        else:
            if conn: B0 += v[idx]
            else: A0 += v[idx]
    return A1 * B0 - A0 * B1


def XN_np(m, wts):
    v = np.zeros(30)
    v[st2(canon((0, 1, 2, 3)), 0)] = 1.0
    v[st2(canon((0, 1, 0, 2)), 1)] = wts[0]
    for h in range(m):
        v = apply_hub_np(v, wts[1 + 4 * h: 5 + 4 * h])
    return extract_np(v)


def apply_partial_np(v, xs, T):
    """Partial hub: z ~ T (subset of {0,1,2,3}); xs = dict v->weight."""
    v = np.asarray(v, dtype=float)
    nv = np.zeros(30)
    Tl = sorted(T)
    for r in range(len(Tl) + 1):
        for S in itertools.combinations(Tl, r):
            w = 1.0
            for i in S:
                w *= xs[i]
            si = SUBSETS4.index(tuple(sorted(S)))
            col = np.where(LEGAL[si], v[::2], 0.0)
            np.add.at(nv, TGT_ST[si], w * col)
            col1 = np.where(LEGAL[si], v[1::2], 0.0)
            np.add.at(nv, TGT_ST[si] + 1, w * col1)
    return nv


def XN_partial(m, wts, T, xs):
    v = np.zeros(30)
    v[st2(canon((0, 1, 2, 3)), 0)] = 1.0
    v[st2(canon((0, 1, 0, 2)), 1)] = wts[0]
    for h in range(m):
        v = apply_hub_np(v, wts[1 + 4 * h: 5 + 4 * h])
    v = apply_partial_np(v, xs, T)
    return extract_np(v)


def exact_ratio(m, wts, hubw):
    """Exact Fraction rho via the Fraction transfer machine."""
    wts = [Fr(x) for x in wts]
    hubw = [Fr(x) for x in hubw]
    v = initial2(Fr(1))
    for h in range(m):
        v = apply_hub2_frac(v, wts[1 + 4 * h: 5 + 4 * h])
    X0 = extract_X2(v)
    v2 = apply_hub2_frac(v, hubw)
    X1 = extract_X2(v2)
    fac = (1 + hubw[0] + hubw[2]) ** 2 * (1 + hubw[1] + hubw[3]) ** 2
    # rho = X1 / (fac * X0); report sign(X1)*sign(X0) and X1 exactly
    return X0, X1, fac


def g0_gate():
    rng = random.Random(13010)
    ok = True
    rows = []
    for m in range(0, 5):
        for rep in range(3):
            wts = [rng.randint(1, 6) for _ in range(1 + 4 * m)]
            xt = transfer_X_noF(m, [Fr(x) for x in wts])
            xb = brute_X_noF(m, wts)
            good = (xt == Fr(xb))
            ok = ok and good
            rows.append({"m": m, "rep": rep, "ok": bool(good)})
    return ok, rows


def sample_weights(rng, kind, m):
    """Return (base weights length 1+4m, hub weights length 4)."""
    if kind == "uniform_small":
        return ([1] + [rng.choice([1, 2, 3, 4, 5, 6]) for _ in range(4 * m)],
                [rng.choice([1, 2, 3, 4, 5, 6]) for _ in range(4)])
    if kind == "loguniform":
        lo, hi = np.log(1e-4), np.log(1e4)
        return ([1.0] + [float(np.exp(rng.uniform(lo, hi))) for _ in range(4 * m)],
                [float(np.exp(rng.uniform(lo, hi))) for _ in range(4)])
    if kind == "extreme_ratio":
        # one huge spoke among small ones, per hub and in hub
        base = [1]
        for h in range(m):
            xs = [rng.uniform(0.5, 2) for _ in range(4)]
            xs[rng.randrange(4)] = rng.uniform(1e3, 1e6)
            base += xs
        hw = [rng.uniform(0.5, 2) for _ in range(4)]
        hw[rng.randrange(4)] = rng.uniform(1e3, 1e6)
        return base, hw
    if kind == "near_zero":
        base = [1] + [rng.choice([1e-6, 1e-4, 1.0]) for _ in range(4 * m)]
        return base, [rng.choice([1e-6, 1e-4, 1.0]) for _ in range(4)]
    raise ValueError(kind)


def g1_scan(n_per_kind=400, m_list=(2, 3, 5, 8, 12)):
    rng = random.Random(13011)
    kinds = ["uniform_small", "loguniform", "extreme_ratio", "near_zero"]
    tot = flips = zeros = 0
    worst = []
    t0 = time.time()
    for m in m_list:
        for kind in kinds:
            for rep in range(n_per_kind):
                base, hw = sample_weights(rng, kind, m)
                X0 = XN_np(m, base)
                # merged hub: append hub weights as (m+1)-th hub
                X1 = XN_np(m + 1, list(base) + list(hw))
                if X0 == 0.0 or X1 == 0.0:
                    zeros += 1
                    continue
                tot += 1
                if (X0 < 0) != (X1 < 0):
                    flips += 1
                    print("FLOAT SIGN FLIP m=%d kind=%s rep=%d X0=%.6g X1=%.6g"
                          % (m, kind, rep, X0, X1), flush=True)
                rho = X1 / ( ((1 + hw[0] + hw[2]) ** 2) * ((1 + hw[1] + hw[3]) ** 2) * X0)
                worst.append((abs(rho), m, kind, rep, base, hw))
    worst.sort(key=lambda t: t[0])
    print("g1 float screen: %d pts, %d flips, %d zeros [%.1fs]"
          % (tot, flips, zeros, time.time() - t0), flush=True)
    # report the five smallest ratios for structural reading
    for (r, m, kind, rep, base, hw) in worst[:5]:
        print("  worst: |rho|=%.3e m=%d kind=%s hubw=%s" % (r, m, kind, hw), flush=True)
    # exact confirmation on the 40 smallest |rho| samples + 60 random others
    confirm = {"n": 0, "flips": 0, "min_ratio_float": worst[0][0] if worst else None,
               "min_ratio_exact_num": None, "min_ratio_exact_den": None}
    picks = worst[:40] + rng.sample(worst[40:], min(60, max(0, len(worst) - 40))) if len(worst) > 40 else worst
    minnum = None
    for (r, m, kind, rep, base, hw) in picks:
        bq = [Fr(str(x)) if isinstance(x, float) else Fr(x) for x in base]
        hq = [Fr(str(x)) if isinstance(x, float) else Fr(x) for x in hw]
        X0, X1, fac = exact_ratio(m, bq, hq)
        confirm["n"] += 1
        if (X0 < 0) != (X1 < 0):
            confirm["flips"] += 1
            print("EXACT SIGN FLIP m=%d kind=%s X0=%s X1=%s" % (m, kind, X0, X1), flush=True)
        if X0 < 0 and X1 < 0:
            r_ex = X1 / (fac * X0)
            if minnum is None or r_ex < minnum:
                minnum = r_ex
                confirm["min_ratio_exact_num"] = str(r_ex.numerator)
                confirm["min_ratio_exact_den"] = str(r_ex.denominator)
    print("g1 exact confirm: %d pts, %d flips, min exact ratio = %s"
          % (confirm["n"], confirm["flips"],
             None if minnum is None else float(minnum)), flush=True)
    return {"float_points": tot, "float_flips": flips, "zeros": zeros,
            "confirm": confirm}


def g2_partial_hub(n_per=60, m_list=(2, 3, 5, 8)):
    """Partial-hub star-law scan on N_m: T subset of {0,1,2,3}, |T| = 2,3,4."""
    rng = random.Random(13012)
    tot = flips = zeros = 0
    for m in m_list:
        for rep in range(n_per):
            base = [1] + [rng.choice([1, 2, 3, 5, 8]) for _ in range(4 * m)]
            X0 = XN_np(m, base)
            if X0 == 0.0:
                zeros += 1
                continue
            for T in itertools.combinations(range(4), 2):
                xs = {i: rng.choice([1, 2, 3, 5, 8, 1000]) for i in T}
                X1 = XN_partial(m, base, T, xs)
                tot += 1
                if X1 == 0.0:
                    zeros += 1
                    continue
                if (X0 < 0) != (X1 < 0):
                    flips += 1
                    print("PARTIAL-HUB FLIP m=%d T=%s xs=%s X0=%.6g X1=%.6g"
                          % (m, T, xs, X0, X1), flush=True)
            for T in [(0, 1, 2), (0, 2, 1), (1, 2, 3), (0, 1, 3), (0, 2, 3)]:
                xs = {i: rng.choice([1, 2, 3, 5, 8]) for i in T}
                X1 = XN_partial(m, base, T, xs)
                tot += 1
                if X1 == 0.0:
                    zeros += 1
                    continue
                if (X0 < 0) != (X1 < 0):
                    flips += 1
                    print("PARTIAL-HUB FLIP m=%d T=%s xs=%s X0=%.6g X1=%.6g"
                          % (m, T, xs, X0, X1), flush=True)
            # full hub (4 spokes)
            xs = {i: rng.choice([1, 2, 3, 5, 8]) for i in range(4)}
            X1 = XN_partial(m, base, (0, 1, 2, 3), xs)
            tot += 1
            if X1 == 0.0:
                zeros += 1
            elif (X0 < 0) != (X1 < 0):
                flips += 1
                print("FULL-HUB FLIP m=%d xs=%s" % (m, xs), flush=True)
    print("g2 partial-hub scan: %d pts, %d flips, %d zeros" % (tot, flips, zeros), flush=True)
    return {"points": tot, "flips": flips, "zeros": zeros}


def main():
    t0 = time.time()
    print("g0: transfer vs brute ...", flush=True)
    ok0, rows0 = g0_gate()
    print("g0:", "PASS" if ok0 else "FAIL", flush=True)
    g1 = g1_scan()
    g2 = g2_partial_hub()
    data = {"gate0_pass": ok0, "gate0_rows": rows0, "g1": g1, "g2": g2,
            "elapsed_s": round(time.time() - t0, 1)}
    fn = out("finiten", "r1301_rho_scale.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
