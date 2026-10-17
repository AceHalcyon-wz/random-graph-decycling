# -*- coding: utf-8 -*-
"""R1327: adversarial test of the t-ramp monotonicity conjecture.

Conjecture TR: for realizable u with P(u) <= 0, all x >= 0, all 0 <= s < t:
    P(A4(t*x) u) <= P(A4(s*x) u)   (f non-increasing along the ray).

This would give S4 (t=1 vs s=0) and the whole family chain:
    X_{m+1} = f_m(1) <= f_m(0) = X_m.

Test: maximize f(t2)-f(t1) over x (log-parametrized) for realizable u,
family states, and (decisive) generic/merge-cone states as contrast.
Also checks t-range up to 3-4.
"""
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, st2, merge_blocks, SUBSETS4, canon  # noqa: E402
from research.r1325_mine import P_of15, gen_realizable, embed  # noqa: E402
from research.r1320_star_cone import state_at  # noqa: E402
import numpy as np  # noqa: E402
import scipy.optimize as so  # noqa: E402


def star15(u, xs):
    out = [0] * 15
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
            wgt = 1.0
            for i in S:
                wgt *= float(xs[i])
            out[PARTS.index(pi2)] += float(val) * wgt
    return out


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


def Pf(u):
    return float(P_of15(u))


def ramp_F(u):
    return lambda xs, t: Fraction(P_of15(star15F(u, [t * x for x in xs])))


def adv_ramp(uf, t1, t2, seed=0):
    """max over x of P(A4(t2 x)u) - P(A4(t1 x)u); float."""
    def neg(t):
        xs = [np.exp(tt) for tt in t]
        return -(Pf(star15(uf, [t2 * x for x in xs]))
                 - Pf(star15(uf, [t1 * x for x in xs])))
    res = so.differential_evolution(neg, [(-4, 4)] * 4, seed=seed,
                                    maxiter=70, tol=1e-10)
    best = res.x
    res2 = so.minimize(neg, best, method="Nelder-Mead",
                       options={"maxiter": 4000, "xatol": 1e-11, "fatol": 1e-13})
    xb = res2.x if res2.fun < res.fun else best
    xs = [Fraction(str(round(float(np.exp(t)), 6))) for t in xb]
    f = ramp_F([Fraction(t) for t in uf])
    d_ex = f(xs, Fraction(t2)) - f(xs, Fraction(t1))
    return -min(res.fun, res2.fun), str(d_ex)


def main():
    rng = random.Random(13280)
    rep_out = {"realizable": [], "family": [], "generic": []}

    # realizable
    print("== realizable ==", flush=True)
    Aset = gen_realizable(rng, 20)
    worst = -1e300
    for idx, a in enumerate(Aset):
        u = [float(t) for t in a["u"]]
        P0 = Pf(u)
        if P0 > 0:
            continue
        for (t1, t2) in [(Fraction(0), Fraction(1)),
                         (Fraction(1, 2), Fraction(1)),
                         (Fraction(0), Fraction(2)),
                         (Fraction(1), Fraction(3))]:
            fm, dex = adv_ramp(u, t1, t2, seed=100 + idx)
            worst = max(worst, fm)
            rep_out["realizable"].append({"idx": idx, "t1": str(t1),
                                          "t2": str(t2), "float": fm, "exact": dex})
    print("realizable worst ramp-increase:", worst, flush=True)

    # family
    print("== family ==", flush=True)
    wr = random.Random(13281)
    for m in (2, 3):
        for trial in range(2):
            v = [Fraction(0)] * 30
            v[st2(canon((0, 1, 2, 3)), 0)] = Fraction(1)
            v[st2(canon((0, 1, 0, 2)), 1)] = Fraction(wr.randint(1, 4))
            for h in range(m):
                v = state_at(v, [Fraction(wr.randint(1, 5)) for _ in range(4)])
            u = [float(v[st2(PARTS[k], 0)]) for k in range(15)]
            P0 = Pf(u)
            for (t1, t2) in [(Fraction(0), Fraction(1)),
                             (Fraction(0), Fraction(3))]:
                fm, dex = adv_ramp(u, t1, t2, seed=400 + m)
                rep_out["family"].append({"m": m, "trial": trial, "t1": str(t1),
                                          "t2": str(t2), "P0": P0,
                                          "float": fm, "exact": dex})
                print("  m=", m, "trial", trial, "P0=", P0, "ramp+:", fm, flush=True)

    # generic states with P<=0 (former violators / random)
    print("== generic ==", flush=True)
    gworst = -1e300
    for rep in range(12):
        u = [Fraction(rng.randint(0, 3)) for _ in range(15)]
        u[PARTS.index((0, 1, 2, 3))] = Fraction(rng.randint(1, 3))
        if P_of15(u) > 0:
            continue
        uf = [float(t) for t in u]
        fm, dex = adv_ramp(uf, Fraction(0), Fraction(1), seed=700 + rep)
        gworst = max(gworst, fm)
        rep_out["generic"].append({"rep": rep, "float": fm, "exact": dex})
    print("generic worst ramp-increase:", gworst, flush=True)

    p = out("finiten", "r1327_ramp.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(rep_out, fh, ensure_ascii=False, indent=1, default=str)
    print("saved:", p)


if __name__ == "__main__":
    main()
