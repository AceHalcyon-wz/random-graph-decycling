# -*- coding: utf-8 -*-
"""R1331: the coefficient-domination sufficient condition (C-cub).

(C-cub) for realizable u with P(u)<=0, all x>0:
  (a) a2(x) <= 0   <=>  T_ij := <u, M_ij u>_R + P(u) <= 0 for all six pairs;
  (b) a4(x) <= 0;
  (c) a3(x) <= 0  or  a3(x)^3 <= 4 a4(x)^2 * (-a1(x)).
(C-cub) => f'(t) <= 0 on [0,inf) => t-ramp => S4 => family closure.

This script:
  1. exact pairwise T_ij test (no optimization);
  2. adversarial search for a4 > 0;
  3. adversarial search for cub-violation (a3>0 and a3^3 > 4 a4^2|a1|);
  4. saves JSON.
"""
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, merge_blocks  # noqa: E402
from research.r1325_mine import gen_realizable, P_of15  # noqa: E402
import numpy as np  # noqa: E402
import scipy.optimize as so  # noqa: E402

# R_s and pair-merge matrices
lam_a3 = []; lam_B = []; lam_A = []; lam_G = []
for k in range(15):
    pi = PARTS[k]
    uv = (pi[0] == pi[2]); ab = (pi[1] == pi[3])
    cross = ((pi[1] == pi[0] and pi[3] == pi[2]) or
             (pi[1] == pi[2] and pi[3] == pi[0]))
    lam_A.append(1 if not ab else 0); lam_B.append(1 if ab else 0)
    lam_a3.append(1 if (not uv) and (not ab) and (not cross) else 0)
    lam_G.append(1 if (not uv) and (ab or cross) else 0)
lam_a3 = np.array(lam_a3, float); lam_B = np.array(lam_B, float)
lam_A = np.array(lam_A, float); lam_G = np.array(lam_G, float)
R = np.outer(lam_a3, lam_B) - np.outer(lam_A, lam_G)
Rs = R + R.T


def Mij(i, j):
    Mx = np.zeros((15, 15))
    for k in range(15):
        pi = PARTS[k]
        if pi[i] == pi[j]:
            continue
        pi2 = merge_blocks(pi, (i, j))
        Mx[PARTS.index(pi2), k] += 1
    return Mx


def coeffs_exact(a1u, xr, n=5):
    def f(t):
        st = [Fraction(0)] * 15
        for k in range(15):
            pi = PARTS[k]; val = a1u[k]
            if val == 0:
                continue
            for S in [s for r in range(5) for s in
                      __import__("itertools").combinations(range(4), r)]:
                blocks = [pi[i] for i in S]
                if len(set(blocks)) != len(blocks):
                    continue
                pi2 = merge_blocks(pi, S)
                wgt = Fraction(1)
                for i in S:
                    wgt *= t * xr[i]
                st[PARTS.index(pi2)] += val * wgt
        A = B = a3 = G = 0
        for k in range(15):
            pi = PARTS[k]
            uv = (pi[0] == pi[2]); ab = (pi[1] == pi[3])
            cr = ((pi[1] == pi[0] and pi[3] == pi[2]) or
                  (pi[1] == pi[2] and pi[3] == pi[0]))
            v = st[k]
            if ab:
                B += v
            else:
                A += v
            if (not uv) and (not ab) and (not cr):
                a3 += v
            if (not uv) and (ab or cr):
                G += v
        return a3 * B - A * G
    M = []; b = []
    for j in range(n):
        tj = Fraction(j)
        M.append([tj ** k for k in range(n)])
        b.append(f(tj))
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
    rng = random.Random(13310)
    A_ = gen_realizable(rng, 25)
    pairs = [(0, 1), (0, 3), (1, 2), (2, 3), (0, 2), (1, 3)]
    Ms = {p: Mij(*p) for p in pairs}

    results = {"T_ij_viol": {}, "T_ij_worst": {}, "a4_viol": 0, "cub_viol": 0}
    ntest = 0
    for a in A_:
        u_F = a["u"]
        u = np.array([float(t) for t in u_F])
        P0 = 0.5 * u @ Rs @ u
        if P0 > 1e-9:
            continue
        ntest += 1
        # (a) exact pairwise
        for p in pairs:
            T = (u @ Rs @ (Ms[p] @ u)) + P0
            if p not in results["T_ij_worst"] or T > results["T_ij_worst"][p]:
                results["T_ij_worst"][p] = float(T)
            if T > 1e-7 * max(1.0, abs(P0)):
                results["T_ij_viol"][p] = results["T_ij_viol"].get(p, 0) + 1
        # (b),(c) adversarial over x
        def vals(xs):
            xr = [Fraction(str(round(float(x), 8))).limit_denominator(10 ** 8)
                  for x in xs]
            c = coeffs_exact(u_F, xr)
            return [float(t) for t in c[1:5]], c

        def neg_a4(z):
            xs = [np.exp(zz) for zz in z]
            vals_, _ = vals(xs)
            return -vals_[3]

        res = so.differential_evolution(neg_a4, [(-4, 4)] * 4, seed=17,
                                        maxiter=60, tol=1e-10)
        xs = [np.exp(float(t)) for t in res.x]
        v4, c4 = vals(xs)
        if v4[3] > 1e-6 * max(1.0, abs(P0)):
            results["a4_viol"] += 1
            if results["a4_viol"] <= 3:
                print("A4 VIOL:", v4, flush=True)

        def neg_cub(z):
            xs = [np.exp(zz) for zz in z]
            vals_, _ = vals(xs)
            a1, a2, a3, a4 = vals_
            if a3 <= 0:
                return 0.0
            return -(a3 ** 3 - 4 * (a4 ** 2) * (-a1))

        res2 = so.differential_evolution(neg_cub, [(-4, 4)] * 4, seed=23,
                                         maxiter=70, tol=1e-10)
        xs2 = [np.exp(float(t)) for t in res2.x]
        v2, c2 = vals(xs2)
        a1, a2, a3, a4 = v2
        if a3 > 0 and a3 ** 3 > 4 * (a4 ** 2) * (-a1) + 1e-6 * max(1.0, abs(P0)):
            results["cub_viol"] += 1
            if results["cub_viol"] <= 3:
                print("CUB VIOL:", "a1,a3,a4=", a1, a3, a4, flush=True)
            # deeper diagnostics: exact f'(t*) sign and f(1)-f(0)
            xr = [Fraction(str(round(x, 8))).limit_denominator(10 ** 8) for x in xs2]
            c_ex = coeffs_exact(u_F, xr)
            A1_, A2_, A3_, A4_ = c_ex[1], c_ex[2], c_ex[3], c_ex[4]
            tstar = Fraction(str(round(a3 / (-2 * a4), 9))).limit_denominator(10 ** 9)
            fp = A1_ + 2 * A2_ * tstar + 3 * A3_ * tstar ** 2 + 4 * A4_ * tstar ** 3
            f1 = c_ex[0] + A1_ + A2_ + A3_ + A4_
            f0 = c_ex[0]
            print("   diag: a2=", A2_, " f'(t*)=", str(fp)[:40], " sign=", "POS" if fp > 0 else ("NEG" if fp < 0 else "0"),
                  " f1-f0=", str(f1 - f0)[:40], " sign=", "POS" if f1 - f0 > 0 else ("NEG" if f1 - f0 < 0 else "0"), flush=True)
            if fp > 0:
                results["ramp_counterexample"] = {"fp": str(fp), "tstar": str(tstar),
                                                  "a1": str(A1_), "a2": str(A2_),
                                                  "a3": str(A3_), "a4": str(A4_),
                                                  "x": [str(v) for v in xr]}

    results["samples"] = ntest
    for key in ("T_ij_viol", "T_ij_worst"):
        results[key] = {str(k): v for k, v in results[key].items()}
    p = out("finiten", "r1331_ccub.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(results, fh, ensure_ascii=False, indent=1, default=str)
    print(json.dumps(results, ensure_ascii=False)[:500])
    print("saved:", p)


if __name__ == "__main__":
    main()
