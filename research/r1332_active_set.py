# -*- coding: utf-8 -*-
"""R1332: active-set exploration for S4 -- find states closest to violation.

For realizable u with P(u) <= 0: compute margin(u) = max_x P(A4(x) u)
(adversarial, float search + exact recheck at the argmax).
Record the least-negative margins and the structure of the near-equality
states (network size, weights). Also family-chain states.
"""
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, merge_blocks, SUBSETS4, st2, canon  # noqa: E402
from research.r1320_star_cone import state_at  # noqa: E402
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


def star15f(u, xs):
    out = [0.0] * 15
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
                wgt *= xs[i]
            out[PARTS.index(pi2)] += val * wgt
    return out


def Pf(u):
    return float(P_of15(u))


def adv_max(uF, uf, seed):
    def neg(t):
        xs = [np.exp(tt) for tt in t]
        return -Pf(star15f(uf, xs))
    res = so.differential_evolution(neg, [(-6, 6)] * 4, seed=seed,
                                    maxiter=90, tol=1e-11)
    xs = [Fraction(str(round(float(np.exp(t)), 6))) for t in res.x]
    ex = P_of15(star15F(uF, xs))
    return -res.fun, ex, xs


def main():
    rng = random.Random(13320)
    A_ = gen_realizable(rng, 40)
    rows = []
    worst = None
    for idx, a in enumerate(A_):
        uF = a["u"]
        if P_of15(uF) > 0:
            continue
        uf = [float(t) for t in uF]
        P0 = Pf(uF)
        fm, ex, xs = adv_max(uF, uf, seed=100 + idx)
        ratio = float(ex) / abs(P0) if P0 != 0 else None
        rows.append({"idx": idx, "nv": a["nv"], "m": a["m"], "P0": P0,
                     "max_float": fm, "exact": str(ex),
                     "ratio_exact_over_P0": ratio})
        # track least negative exact value relative to scale
        score = (float(ex) / abs(P0)) if P0 != 0 else (0.0 if ex <= 0 else 1e9)
        if worst is None or score > worst[0]:
            worst = (score, idx, a["nv"], a["m"], P0, str(ex))
    rows.sort(key=lambda r: (r["ratio_exact_over_P0"] is None,
                             -(r["ratio_exact_over_P0"] or 0)))
    print("=== least-negative margins (ratio exact/P0, closer to 0 = more active) ===")
    for r in rows[:8]:
        print("  idx", r["idx"], "nv", r["nv"], "m", r["m"], "P0", r["P0"],
              "ratio", None if r["ratio_exact_over_P0"] is None else round(r["ratio_exact_over_P0"], 6))
    print("worst:", worst)

    # family states margins
    wr = random.Random(13321)
    fam = []
    for m in (1, 2, 3):
        v = [Fraction(0)] * 30
        v[st2(canon((0, 1, 2, 3)), 0)] = Fraction(1)
        v[st2(canon((0, 1, 0, 2)), 1)] = Fraction(wr.randint(1, 4))
        for h in range(m):
            v = state_at(v, [Fraction(wr.randint(1, 5)) for _ in range(4)])
        uF = [v[st2(PARTS[k], 0)] for k in range(15)]
        uf = [float(t) for t in uF]
        P0 = Pf(uF)
        fm, ex, xs = adv_max(uF, uf, seed=500 + m)
        fam.append({"m": m, "P0": P0, "max_float": fm, "exact": str(ex)})
        print("family m=", m, "P0=", P0, " max P(A4)=", ex)
    p = out("finiten", "r1332_active_set.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"rows": rows[:30], "family": fam}, fh,
                  ensure_ascii=False, indent=1, default=str)
    print("saved:", p)


if __name__ == "__main__":
    main()
