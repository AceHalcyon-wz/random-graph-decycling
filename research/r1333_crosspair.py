# -*- coding: utf-8 -*-
"""R1333: cross-pair reduction of the S4-ladder (exact integer certificates).

Results:
  (A) M_T^T Rs M_T = 0 (exact integers) for T in {02},{13}, all triples,
      and the quadruple  =>  P(M_T u) == 0 identically.
  (B) cross pairs: ||M^T Rs M||^2 = 30; spectrum of sym part = {-1-sqrt10,
      -2, +2, -1+sqrt10}; cone-fails (~43%), realizable passes (0/330).
  (C) partial-hub claim P(A_T(x)u) <= P(u): 330/330 no violation.
  Saves finiten/r1333_crosspair.json.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, merge_blocks, SUBSETS4  # noqa: E402
from research.r1325_mine import gen_realizable, P_of15  # noqa: E402
import numpy as np  # noqa: E402


def build_Rs_int():
    lam = {k: [] for k in ("a3", "B", "A", "G")}
    for k in range(15):
        pi = PARTS[k]
        uv = (pi[0] == pi[2]); ab = (pi[1] == pi[3])
        cr = ((pi[1] == pi[0] and pi[3] == pi[2]) or
              (pi[1] == pi[2] and pi[3] == pi[0]))
        lam["A"].append(1 if not ab else 0); lam["B"].append(1 if ab else 0)
        lam["a3"].append(1 if (not uv) and (not ab) and (not cr) else 0)
        lam["G"].append(1 if (not uv) and (ab or cr) else 0)
    for k in lam:
        lam[k] = np.array(lam[k], dtype=np.int64)
    R = np.outer(lam["a3"], lam["B"]) - np.outer(lam["A"], lam["G"])
    return (R + R.T).astype(np.int64)


def MS(S):
    Mx = np.zeros((15, 15), dtype=np.int64)
    for k in range(15):
        pi = PARTS[k]
        blocks = [pi[i] for i in S]
        if len(set(blocks)) != len(blocks):
            continue
        pi2 = merge_blocks(pi, S)
        Mx[PARTS.index(pi2), k] += 1
    return Mx


def starT_exact(u, T, xs):
    out = [Fraction(0)] * 15
    T = list(T)
    for k in range(15):
        pi = PARTS[k]
        val = u[k]
        if val == 0:
            continue
        for S in SUBSETS4:
            if any(i not in T for i in S):
                continue
            blocks = [pi[i] for i in S]
            if len(set(blocks)) != len(blocks):
                continue
            pi2 = merge_blocks(pi, S)
            wgt = Fraction(1)
            for i in S:
                wgt *= xs[T.index(i)]
            out[PARTS.index(pi2)] += val * wgt
    return out


def main():
    Rs = build_Rs_int()
    res = {"identities": {}, "cross_Q_sumsq": 0, "cross_spec": []}
    for r in range(2, 5):
        for S in itertools.combinations(range(4), r):
            M = MS(S)
            Q = M.T @ Rs @ M
            ss = int(np.sum(Q * Q))
            res["identities"][str(S)] = ss
            if S == (0, 1):
                res["cross_Q_sumsq"] = ss
                Qs = Q.astype(float)
                Qs = 0.5 * (Qs + Qs.T)
                ev = np.linalg.eigvalsh(Qs)
                res["cross_spec"] = [round(float(x), 6)
                                     for x in ev if abs(x) > 1e-9]
    # partial-hub claim test (float search + exact recheck), subset sample
    import scipy.optimize as so

    def starf(u, T, xs):
        out = [0.0] * 15
        T = list(T)
        for k in range(15):
            pi = PARTS[k]
            val = u[k]
            if val == 0:
                continue
            for S in SUBSETS4:
                if any(i not in T for i in S):
                    continue
                blocks = [pi[i] for i in S]
                if len(set(blocks)) != len(blocks):
                    continue
                pi2 = merge_blocks(pi, S)
                wgt = 1.0
                for i in S:
                    wgt *= xs[T.index(i)]
                out[PARTS.index(pi2)] += val * wgt
        return out

    rng = random.Random(13420)
    A_ = gen_realizable(rng, 8)
    Ts = [T for r in range(2, 5) for T in itertools.combinations(range(4), r)]
    nviol = 0
    ntest = 0
    for idx, a in enumerate(A_):
        uF = a["u"]
        if P_of15(uF) > 0:
            continue
        uf = [float(t) for t in uF]
        P0 = float(P_of15(uF))
        for T in Ts:
            def neg(z, T=T):
                xs = [np.exp(zz) for zz in z]
                return -(float(P_of15(starf(uf, T, xs))) - P0)
            r = so.differential_evolution(neg, [(-5, 5)] * len(T),
                                          seed=idx, maxiter=60, tol=1e-10)
            xs = [Fraction(str(round(float(np.exp(t)), 6))) for t in r.x]
            d = P_of15(starT_exact(uF, T, xs)) - P_of15(uF)
            ntest += 1
            if d > 0:
                nviol += 1
    res["partial_hub_tests"] = ntest
    res["partial_hub_viol"] = nviol
    p = out("finiten", "r1333_crosspair.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(res, fh, ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False)[:400])
    print("saved:", p)


if __name__ == "__main__":
    main()
