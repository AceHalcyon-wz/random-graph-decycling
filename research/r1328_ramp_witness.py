# -*- coding: utf-8 -*-
"""R1328b: decisive test of the t-ramp monotonicity conjecture at the
(a_3-positive) witness configuration of R1327-follow-up sample 2.

Rebuilds the sample, finds x* maximizing the t^3-coefficient a_3(x),
extracts exact f(t) = P(A4(t x*) u) coefficients, and checks monotonicity.
"""
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, merge_blocks, SUBSETS4  # noqa: E402
from research.r1325_mine import gen_realizable, P_of15  # noqa: E402
import numpy as np  # noqa: E402
import scipy.optimize as so  # noqa: E402


def star15F(u, xs):
    out = [Fraction(0)] * 15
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
            out[PARTS.index(pi2)] += val * wgt
    return out


def f_exact(u, xr, t):
    return P_of15(star15F(u, [t * x for x in xr]))


def interp_coeffs(u, xr, maxk=5):
    """exact coefficients a_k of t -> f(t) on nodes t=0..maxk."""
    n = maxk + 1
    M = []
    b = []
    for j in range(n):
        t = Fraction(j)
        M.append([t ** k for k in range(n)])
        b.append(f_exact(u, xr, t))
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
    rng = random.Random(13291)
    A_ = gen_realizable(rng, 5)
    u = A_[2]["u"]
    print("sample2: nv", A_[2]["nv"], "m", A_[2]["m"], "P0", P_of15(u), flush=True)
    print("support:", [(PARTS[k], u[k]) for k in range(15) if u[k]], flush=True)

    def a3_float(logx):
        xr = [Fraction(str(round(float(np.exp(t)), 6))) for t in logx]
        coefs = interp_coeffs(u, xr)
        return float(coefs[3])

    res = so.differential_evolution(lambda t: -a3_float(t), [(-2.5, 2.5)] * 4,
                                    seed=7, maxiter=60, tol=1e-10)
    xstar = [Fraction(str(round(float(np.exp(t)), 6))) for t in res.x]
    coefs = interp_coeffs(u, xstar)
    print("x* =", [str(t) for t in xstar], flush=True)
    print("a_k at x*: ", [str(c)[:40] for c in coefs], flush=True)

    # monotonicity check on fine exact grid
    mono = True
    prev = None
    for j in range(0, 33):
        t = Fraction(j, 32)
        val = f_exact(u, xstar, t)
        if prev is not None and val > prev:
            mono = False
            print("  INCREASE at t=", str(t), ":", str(prev)[:30], "->",
                  str(val)[:30], flush=True)
        prev = val
    print("monotone on [0,1]:", mono, flush=True)
    # also wider range
    mono4 = True
    prev = None
    for j in range(0, 17):
        t = Fraction(j, 4)
        val = f_exact(u, xstar, t)
        if prev is not None and val > prev:
            mono4 = False
            print("  INCREASE(w) at t=", str(t), ":", str(prev)[:30], "->",
                  str(val)[:30], flush=True)
        prev = val
    print("monotone on [0,4]:", mono4, flush=True)

    p = out("finiten", "r1328_ramp_witness.json")
    import json
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"xstar": [str(t) for t in xstar],
                   "coefs": [str(c) for c in coefs],
                   "mono01": bool(mono), "mono04": bool(mono4)},
                  fh, ensure_ascii=False, indent=1)
    print("saved:", p)


if __name__ == "__main__":
    main()
