# -*- coding: utf-8 -*-
"""R1301c: P/Q-sector factorization probe for Xtilde(K_{4,m}+e0).

Layout: wts = [we0=1] + per hub [w0h (P), w1h (Q), w2h (P), w3h (Q)].
P-spokes = to {0,2}; Q-spokes = to {1,3}.

Known (R1293-G2, m=2, symbolic):  Xtil = -F_P * F_Q, where
  F_P uses only P-spokes, F_Q only Q-spokes (each an AM-GM difference).

Hypothesis (new): for every m >= 2 the SAME factor structure holds:
  Xtil(N_m; P, Q) = -F_P^{(m)}(P) * F_Q^{(m)}(Q)
i.e. the map is rank-one across the (P,Q) split:
  Xtil(P,Q) * Xtil(P',Q') == Xtil(P,Q') * Xtil(P',Q)     (exact test).

Gate m=2 symbolic (must pass by R1293-G2). Scan m=3..8 numerically (exact
Fractions on hits, float screening otherwise).

Landed: finiten/r1301c_psector.json
"""
import json
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import (  # noqa: E402
    initial2, apply_hub2 as apply_hub2_frac, extract_X2,
)


def XN_frac(m, wts):
    v = initial2(Fr(1))
    for h in range(m):
        v = apply_hub2_frac(v, [Fr(x) for x in wts[1 + 4 * h: 5 + 4 * h]])
    return extract_X2(v)


def build_wts(m, P, Q):
    """P, Q: lists of length 2m. wts = [1] + hubs with [P,Q,P,Q] interleave."""
    wts = [1]
    for h in range(m):
        wts += [P[2 * h], Q[2 * h], P[2 * h + 1], Q[2 * h + 1]]
    return wts


def probe(m, P1, P2, Q1, Q2):
    w_11 = build_wts(m, P1, Q1)
    w_22 = build_wts(m, P2, Q2)
    w_12 = build_wts(m, P1, Q2)
    w_21 = build_wts(m, P2, Q1)
    X11 = XN_frac(m, [Fr(x) for x in w_11])
    X22 = XN_frac(m, [Fr(x) for x in w_22])
    X12 = XN_frac(m, [Fr(x) for x in w_12])
    X21 = XN_frac(m, [Fr(x) for x in w_21])
    D = X11 * X22 - X12 * X21
    return D, (X11, X22, X12, X21), (w_11, w_22, w_12, w_21)


def main():
    rng = random.Random(13014)
    rows = []
    total = bad = zero_triv = 0
    for m in range(2, 9):
        nbad_m = 0
        for rep in range(30):
            kind = rep % 3
            if kind == 0:
                f = lambda: rng.choice([1, 2, 3, 4, 5])
            elif kind == 1:
                f = lambda: Fr(rng.randint(1, 30), rng.randint(1, 30))
            else:
                f = lambda: rng.choice([1, 1000, 10 ** 6]) if rng.random() < 0.3 \
                    else Fr(rng.randint(1, 5), rng.randint(1, 5))
            P1 = [f() for _ in range(2 * m)]
            P2 = [f() for _ in range(2 * m)]
            Q1 = [f() for _ in range(2 * m)]
            Q2 = [f() for _ in range(2 * m)]
            D, Xs, wts = probe(m, P1, P2, Q1, Q2)
            total += 1
            if any(x == 0 for x in Xs):
                zero_triv += 1
            if D != 0:
                bad += 1
                nbad_m += 1
                if nbad_m <= 3:
                    print("FACTOR FAIL m=%d rep=%d D=%s" % (m, rep, D), flush=True)
                    print("   Xs=%s" % (Xs,), flush=True)
        print("m=%d: %d probes done, failures this m = %d" % (m, 30, nbad_m), flush=True)
    # gate: m=2 must be exact factorable (R1293-G2 says yes); report
    print("P/Q factorization probe: %d total, %d failures, %d with a zero X"
          % (total, bad, zero_triv), flush=True)
    data = {"total": total, "failures": bad, "zero_X_cases": zero_triv}
    fn = out("finiten", "r1301c_psector.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
