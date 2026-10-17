# -*- coding: utf-8 -*-
"""R1329: derivative structure of the t-ramp + sign-table verdict.

(a) f'(t) = sum_{S,T} c_ST(t) b_ST(u), c_ST >= 0, b_ST = B(M_S u, M_T u).
    If all b_ST <= 0: ramp monotonicity immediate.
(b) verdict: full table FALSE (violations concentrate on 4-set/3-set terms).
(c) f' has no positive real root (48/48 samples, exact coefficients).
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


def build_Rs():
    lam = {k: [] for k in ('a3', 'B', 'A', 'G')}
    for k in range(15):
        pi = PARTS[k]
        uv = (pi[0] == pi[2])
        ab = (pi[1] == pi[3])
        cross = ((pi[1] == pi[0] and pi[3] == pi[2]) or
                 (pi[1] == pi[2] and pi[3] == pi[0]))
        lam['A'].append(1 if not ab else 0)
        lam['B'].append(1 if ab else 0)
        lam['a3'].append(1 if (not uv) and (not ab) and (not cross) else 0)
        lam['G'].append(1 if (not uv) and (ab or cross) else 0)
    for k in lam:
        lam[k] = np.array(lam[k], float)
    R = np.outer(lam['a3'], lam['B']) - np.outer(lam['A'], lam['G'])
    return R + R.T


def MS(S):
    Mx = np.zeros((15, 15))
    for k in range(15):
        pi = PARTS[k]
        blocks = [pi[i] for i in S]
        if len(set(blocks)) != len(blocks):
            continue
        pi2 = merge_blocks(pi, S)
        Mx[PARTS.index(pi2), k] += 1
    return Mx


def star15F(u, xs):
    o = [Fraction(0)] * 15
    for k in range(15):
        pi = PARTS[k]
        val = u[k]
        if val == 0:
            continue
        for S in SUBSETS4:
            blocks = [pi[i] for i in S]
            if len(set(blocks)) != len(blocks):
                continue
            pi2 = merge_blocks(pi, S)
            wgt = Fraction(1)
            for i in S:
                wgt *= xs[i]
            o[PARTS.index(pi2)] += val * wgt
    return o


def coeffs(u, xr, n=5):
    M, b = [], []
    for j in range(n):
        t = Fraction(j)
        M.append([t ** k for k in range(n)])
        b.append(P_of15(star15F(u, [t * x for x in xr])))
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        b[c], b[piv] = b[piv], b[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        b[c] = b[c] / pv
        for r in range(n):
            if r != c and M[r][c] != 0:
                fac = M[r][c]
                M[r] = [a - fac * bb for a, bb in zip(M[r], M[c])]
                b[r] = b[r] - fac * b[c]
    return b


def main():
    Rs = build_Rs()
    rng = random.Random(13320)
    A_ = gen_realizable(rng, 15)
    subs = [S for r in range(5) for S in itertools.combinations(range(4), r)]
    Ms = {S: MS(S) for S in subs}

    # sign-table verdict
    viol = {}
    ntest = 0
    for aa in A_:
        u = np.array([float(t) for t in aa["u"]])
        if 0.5 * u @ Rs @ u > 0:
            continue
        ntest += 1
        for S in subs:
            for T in subs:
                bval = (Ms[S] @ u) @ Rs @ (Ms[T] @ u)
                if bval > 1e-7 * max(1.0, abs(0.5 * u @ Rs @ u)):
                    viol[(S, T)] = viol.get((S, T), 0) + 1
    subs3 = [S for r in range(4) for S in itertools.combinations(range(4), r)]
    viol3 = {k: v for k, v in viol.items() if k[0] in subs3 and k[1] in subs3}

    # root test
    rng2 = random.Random(13311)
    A2 = gen_realizable(rng2, 12)
    nroot = 0
    npos = 0
    for aa in A2:
        u = aa["u"]
        if P_of15(u) > 0:
            continue
        for rep in range(4):
            xr = [Fraction(rng2.randint(1, 6)) for _ in range(4)]
            c = coeffs(u, xr, 5)
            a1, a2, a3, a4 = [float(t) for t in c[1:5]]
            nroot += 1
            if a4 == 0.0:
                rts = np.roots([3 * a3, 2 * a2, a1])
            else:
                rts = np.roots([4 * a4, 3 * a3, 2 * a2, a1])
            reals = [r.real for r in rts if abs(r.imag) < 1e-8 * max(1, abs(r.real))]
            if reals and max(reals) > 1e-9:
                npos += 1

    data = {"sign_table": {"samples": ntest, "viol_pairs": len(viol),
                           "viol_pairs_no4set": len(viol3),
                           "top": [[list(k), v] for k, v in
                                   sorted(viol.items(), key=lambda kv: -kv[1])[:8]]},
            "root_test": {"samples": nroot, "positive_root_samples": npos}}
    p = out("finiten", "r1329_ramp_deriv.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print(json.dumps(data, ensure_ascii=False)[:600])
    print("saved:", p)


if __name__ == "__main__":
    main()
