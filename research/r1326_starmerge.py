# -*- coding: utf-8 -*-
"""R1326: the "star-merge" inequality W (weaker than R1294-D, still sufficient
for the K_{4,m}+e0 closure).

W:  Q(A_4(x) v) <= (1+x0+x2)^2 (1+x1+x3)^2 * Q(v)   for realizable v.
Equivalently (chain form): X(N_{m+1}) <= c(x) X(N_m) with c>0, X(N_1)=0
=> X(N_m) <= 0 for all m (and <0 for m>=2 by base strictness).

Tests:
  T1  random realizable networks (u 15-dim): adversarial max of
      D(x) = P(A4(x)u) - c(x) P(u).
  T2  family chains m=1..4: adversarial max of D(x).
  T3  contrast: generic/merge-cone states (expect violations).
Exact verification at the reported maximizers.
"""
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, st2, canon  # noqa: E402
from research.r1320_star_cone import (  # noqa: E402
    state_at, state_at_f, X_of_state, X_of_state_f, state_of,
)
from research.r1325_mine import N02_list, P_of15, embed, gen_realizable  # noqa: E402
import numpy as np  # noqa: E402
import scipy.optimize as so  # noqa: E402


def P_of30(v):
    """P via epsilon0-functionals of the 30-vector."""
    A = B = a3 = G = 0
    for k in range(15):
        pi = PARTS[k]
        uv = (pi[0] == pi[2])
        ab = (pi[1] == pi[3])
        cross = ((pi[1] == pi[0] and pi[3] == pi[2]) or
                 (pi[1] == pi[2] and pi[3] == pi[0]))
        val = v[st2(pi, 0)]
        if ab:
            B += val
        else:
            A += val
        if (not uv) and (not ab) and (not cross):
            a3 += val
        if (not uv) and (ab or cross):
            G += val
    return a3 * B - A * G


def c_of(xs):
    return (1 + xs[0] + xs[2]) ** 2 * (1 + xs[1] + xs[3]) ** 2


def D_exact(v, xs):
    """D = P(A4(x)v) - c(x)*P(v), exact (Fraction)."""
    xs = [Fraction(t) for t in xs]
    return P_of30(state_at(v, xs)) - c_of(xs) * P_of30(v)


def adv_D(v, seed=0):
    """max over x in box of D, float search; returns (float_max, xbest, exact_D)."""
    vf = [float(t) for t in v]

    def negobj(t):
        xs = [np.exp(tt) for tt in t]
        return -(P_of30(state_at_f(vf, xs)) - c_of(xs) * P_of30(vf))

    res = so.differential_evolution(negobj, [(-6, 6)] * 4, seed=seed,
                                    maxiter=80, tol=1e-10)
    best = res.x.copy()
    # local polish in float
    res2 = so.minimize(negobj, best, method="Nelder-Mead",
                       options={"maxiter": 2000, "xatol": 1e-10, "fatol": 1e-12})
    xb = res2.x if res2.fun < res.fun else best
    xs = [Fraction(str(round(float(np.exp(t)), 6))) for t in xb]
    try:
        dex = D_exact(v, xs)
    except Exception:
        dex = None
    return -min(res.fun, res2.fun), [float(np.exp(t)) for t in xb], dex


def main():
    rng = random.Random(13260)
    out_rows = []

    # T1: random realizable states
    print("== T1 random realizable networks ==", flush=True)
    Aset = gen_realizable(rng, 24)
    worst1 = None
    for idx, a in enumerate(Aset):
        u = a["u"]
        w = Fraction(rng.randint(1, 3))
        v = embed(u, w)
        fm, xb, dex = adv_D(v, seed=100 + idx)
        if worst1 is None or fm > worst1[0]:
            worst1 = (fm, idx, xb, dex)
        if idx % 6 == 0:
            print("  ", idx, "float max D =", fm, " exact:", dex, flush=True)
    print("T1 worst float:", worst1[0], " exact:", worst1[3], flush=True)

    # T2: family chains
    print("== T2 family chains ==", flush=True)
    wr = random.Random(13261)
    for m in (1, 2, 3):
        v = [Fraction(0)] * 30
        v[st2(canon((0, 1, 2, 3)), 0)] = Fraction(1)
        v[st2(canon((0, 1, 0, 2)), 1)] = Fraction(wr.randint(1, 4))
        for h in range(m):
            v = state_at(v, [Fraction(wr.randint(1, 5)) for _ in range(4)])
        fm, xb, dex = adv_D(v, seed=300 + m)
        print("  m=", m, "X=", X_of_state(v), " max D float:", fm,
              " exact:", dex, flush=True)

    # T3: generic contrast (a former violator)
    v = [Fraction(0)] * 30
    for k in range(15):
        v[st2(PARTS[k], 0)] = Fraction(rng.randint(0, 3))
    u0 = [v[st2(PARTS[k], 0)] for k in range(15)]
    for k in range(15):
        v[st2(PARTS[k], 1)] = 2 * N02_list(u0)[k]
    fm, xb, dex = adv_D(v, seed=500)
    print("generic state max D float:", fm, " exact:", dex, flush=True)

    p = out("finiten", "r1326_starmerge.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"T1_worst_float": worst1[0], "T1_exact": str(worst1[3])},
                  fh, ensure_ascii=False, indent=1)
    print("saved:", p)


if __name__ == "__main__":
    main()
