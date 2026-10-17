# -*- coding: utf-8 -*-
"""
R1349-E -- scalar-budget rewriting of C11 and its two sub-inequalities.

With probabilities (single replica; alpha_i = P(a~y_i), beta_i = P(b~y_i),
ab = P(a~b)):

  C11/Z^2 = [beta2*alpha1 + beta1*alpha2]      (cross double-replica terms)
          + P1 + P2 + P(S~)+2P(P~)+P(Ta~)+P(Tb~)   (same-side positive)
          - [J1 + J2]                          (same-side negative)
          - P(y1!~y2) * P(a!~b)                (double-replica negative)

Two candidate sub-inequalities:
  (S1)  beta2*alpha1 + beta1*alpha2  >=  P(y1!~y2)*P(a!~b)
  (S2)  J1 + J2  <=  P1 + P2 + P(S~)+2P(P~)+P(Ta~)+P(Tb~)

If both hold at value level, C11 >= 0 at value level for all positive
weights.  Report per-config values, tightness, and counterexamples.

Usage: python research/r1349e_scalarbudget.py 5 400
"""
import sys
import itertools
import random
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, padd, monom, build


def probs(n, H, a, b, y1, y2):
    """exact rational single-replica probabilities of the needed classes."""
    m = len(H)
    S1, Ta1, Tb1, P1c, J1, Z1 = build(n, H, y1, a, b)
    S2, Ta2, Tb2, P2c, J2, _ = build(n, H, y2, a, b)

    def ev(P):
        s = Fraction(0)
        for e, c in P.items():
            s += c
        return s

    Z = ev(Z1)
    alpha1 = (ev(Ta1) + ev(J1)) / Z
    beta1 = (ev(Tb1) + ev(J1)) / Z
    alpha2 = (ev(Ta2) + ev(J2)) / Z
    beta2 = (ev(Tb2) + ev(J2)) / Z
    J1p = ev(J1) / Z
    J2p = ev(J2) / Z
    P1p = ev(P1c) / Z
    P2p = ev(P2c) / Z
    # tilde classes: forests with y1!~y2, merged block {y1,y2}
    tS = tP = tTa = tTb = tZ = 0
    ad = 0
    ysep = 0
    for mask in forests(n, H):
        find = comps(n, H, mask)
        if find(y1) == find(y2):
            continue
        ysep += 1
        ca, cb = find(a), find(b)
        xa = (ca == find(y1) or ca == find(y2))
        xb = (cb == find(y1) or cb == find(y2))
        ab_ = (ca == cb)
        tZ += 1
        if xa and xb:
            pass
        elif xa:
            tTa += 1
        elif xb:
            tTb += 1
        elif ab_:
            tP += 1
        else:
            tS += 1
    for mask in forests(n, H):
        find = comps(n, H, mask)
        if find(a) != find(b):
            ad += 1
    PS = tS / Z
    PP = tP / Z
    PTa = tTa / Z
    PTb = tTb / Z
    Py12 = ysep / Z
    Pab = ad / Z
    S1v = beta2 * alpha1 + beta1 * alpha2
    S2v = Py12 * Pab
    Pos2 = P1p + P2p + PS + 2 * PP + PTa + PTb
    N2v = J1p + J2p
    return {"S1": S1v, "N1": S2v, "Pos2": Pos2, "N2": N2v}


def main(nmax=5, trials=400, seed=1349):
    rnd = random.Random(seed)
    st = {"cfg": 0, "S1_fail": 0, "S2_fail": 0, "C11_fail": 0}
    tight = []
    cfg = 0
    for n in range(5, nmax + 1):
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            allp = list(itertools.combinations(range(n), 2))
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            for mm in range(1, min(8, len(free)) + 1):
                for eset in itertools.combinations(free, mm):
                    if rnd.random() > 0.5:
                        continue
                    for a, b, y1, y2 in itertools.permutations(rest, 4):
                        if not (a < b and y1 < y2):
                            continue
                        if cfg >= trials:
                            break
                        try:
                            r = probs(n, list(eset), a, b, y1, y2)
                        except Exception:           # noqa: BLE001
                            continue
                        cfg += 1
                        st["cfg"] += 1
                        if r["S1"] < r["N1"] - 1e-12:
                            st["S1_fail"] += 1
                            if len(tight) < 6 and st["S1_fail"] <= 4:
                                tight.append(("S1", n, list(eset),
                                              (g, a, b, y1, y2),
                                              str(r["S1"]), str(r["N1"])))
                        if r["Pos2"] < r["N2"] - 1e-12:
                            st["S2_fail"] += 1
                        c11 = (r["S1"] - r["N1"]) + (r["Pos2"] - r["N2"])
                        if c11 < -1e-12:
                            st["C11_fail"] += 1
                            if len(tight) < 6:
                                tight.append(("C11", n, list(eset),
                                              (g, a, b, y1, y2), str(c11)))
                    if cfg >= trials:
                        break
                if cfg >= trials:
                    break
            if cfg >= trials:
                break
        print(f"[scalar] n={n}: {st}", flush=True)
        if cfg >= trials:
            break
    print("== scalar-budget summary ==", st, flush=True)
    for t in tight:
        print("example:", t, flush=True)
    return st


if __name__ == "__main__":
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    tr = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    main(nmax, tr)
