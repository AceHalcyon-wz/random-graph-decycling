# -*- coding: utf-8 -*-
"""R1323: consolidated validation for the star-insertion arc (R1320-R1322).

Claims to validate:
  C1  transfer machinery: 4-spoke transfer == brute (done in r1320; re-gate).
  C2  T={1,3} and T={0,2} factorizations (re-check, exact).
  C3  merge identity v^1 = w_e0 * N02 v^0 on random networks (exact).
  C4  quarticity: deg_x X' <= 4 for realizable states (more samples).
  C5  family: exact adversarial max X' < 0 for m = 1..4 (transfer chains).
  C6  generic states: deg can be 5 (contrast).
"""
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, st2, canon, merge_blocks  # noqa: E402
from research.r1320_star_cone import (  # noqa: E402
    X_of_state, state_at, state_of, to3, star_edges,
)
from research.r1292_digon_gate import X_value, forest_masks_and_conn  # noqa: E402
from research.r1322c_quarticity import coeffs_via_derivs  # noqa: E402


def N02_list(w):
    out_ = [0] * 15
    for k in range(15):
        pi = PARTS[k]
        if pi[0] == pi[2]:
            continue
        pi2 = merge_blocks(pi, (0, 2))
        out_[PARTS.index(pi2)] += w[k]
    return out_


def rand_net(rng, nve, p, wmax=3):
    nv = 4 + nve
    edges = [(0, 2)]
    for i in range(nv):
        for j in range(i + 1, nv):
            if (i, j) != (0, 2) and rng.random() < p:
                edges.append((i, j))
    wts = [Fraction(rng.randint(1, wmax)) for _ in range(len(edges))]
    return nv, edges, wts


def main():
    rng = random.Random(13230)
    rep = {"C1": [], "C2": [], "C3": [], "C4": [], "C5": [], "C6": []}

    # C1/C2
    n_ok = 0
    n_tot = 0
    for t in range(8):
        nv, edges, wts = rand_net(rng, rng.choice([0, 1, 2]), 0.55)
        if len(edges) > 9:
            continue
        v = state_of(nv, edges, 0, wts)
        xs = [Fraction(rng.randint(1, 5)) for _ in range(4)]
        xt = X_of_state(state_at(v, xs))
        e2 = star_edges(edges, nv, [0, 1, 2, 3])
        w2 = list(wts) + list(xs)
        xb = X_value(nv + 1, to3(e2), 0, 1, 3, w2,
                     forest_masks_and_conn(nv + 1, to3(e2)))
        n_tot += 1
        if xt == xb:
            n_ok += 1
        else:
            rep["C1"].append({"nv": nv, "xt": str(xt), "xb": str(xb)})
    # C2 factorization for T={0,2} and T={1,3}
    ok = 0
    tot = 0
    for t in range(10):
        nv, edges, wts = rand_net(rng, rng.choice([0, 1, 2]), 0.5)
        if len(edges) > 9:
            continue
        x = Fraction(rng.randint(1, 4))
        y = Fraction(rng.randint(1, 4))
        for T in ([0, 2], [1, 3]):
            e2 = star_edges(edges, nv, T)
            w2 = list(wts) + [x, y]
            xb = X_value(nv + 1, to3(e2), 0, 1, 3, w2,
                         forest_masks_and_conn(nv + 1, to3(e2)))
            x0 = X_value(nv, to3(edges), 0, 1, 3, wts,
                         forest_masks_and_conn(nv, to3(edges)))
            tot += 1
            if xb == (1 + x + y) ** 2 * x0:
                ok += 1
    rep["C2"] = {"pass": ok, "total": tot}

    # C3 merge identity
    ok3 = 0
    tot3 = 0
    for t in range(12):
        nv, edges, wts = rand_net(rng, rng.choice([0, 1, 2]), 0.55)
        if len(edges) > 9:
            continue
        v = state_of(nv, edges, 0, wts)
        w0 = [v[st2(PARTS[k], 0)] for k in range(15)]
        v1pred = [wts[0] * t for t in N02_list(w0)]
        v1real = [v[st2(PARTS[k], 1)] for k in range(15)]
        tot3 += 1
        if v1pred == v1real:
            ok3 += 1
        else:
            rep["C3"].append({"mismatch": [str(a) + '|' + str(b) for a, b in
                                           zip(v1pred, v1real)]})
    rep["C3"] = {"pass": ok3, "total": tot3}

    # C4 quarticity on realizable states
    degs = []
    for t in range(30):
        nv, edges, wts = rand_net(rng, rng.choice([1, 2, 3]),
                                  rng.choice([0.4, 0.5, 0.6]), wmax=3)
        if len(edges) > 10:
            continue
        v = state_of(nv, edges, 0, wts)
        D, _ = coeffs_via_derivs(v)
        deg = max((sum(a) for a in D if D[a] != 0), default=0)
        degs.append(deg)
    rep["C4"] = {"degs": degs}

    # C5 family exact adversarial (m=1..4)
    import numpy as np
    import scipy.optimize as so
    fam = []
    wr = random.Random(13231)
    for m in (1, 2, 3, 4):
        for trial in range(2):
            v = [Fraction(0)] * 30
            v[st2(canon((0, 1, 2, 3)), 0)] = Fraction(1)
            v[st2(canon((0, 1, 0, 2)), 1)] = Fraction(wr.randint(1, 4))
            for h in range(m):
                v = state_at(v, [Fraction(wr.randint(1, 5)) for _ in range(4)])
            X0 = X_of_state(v)
            vf = [float(t) for t in v]
            from research.r1320_star_cone import state_at_f, X_of_state_f

            def negobj(t):
                return -X_of_state_f(state_at_f(vf, [np.exp(tt) for tt in t]))

            res = so.differential_evolution(negobj, [(-5, 5)] * 4,
                                            seed=100 + m, maxiter=70, tol=1e-9)
            xs = [Fraction(str(round(float(np.exp(t)), 6))) for t in res.x]
            xex = X_of_state(state_at(v, xs))
            fam.append({"m": m, "trial": trial, "X": str(X0),
                        "Xp_exact": str(xex), "viol": bool(xex > 0)})
    rep["C5"] = fam

    # C6 generic degree contrast
    gen_degs = []
    for t in range(20):
        v = [0] * 30
        for s in (0, 1):
            for k in range(15):
                if s == 1 and not (PARTS[k][0] == PARTS[k][2]):
                    continue
                v[st2(PARTS[k], s)] = rng.choice([0, 1, 2])
        D, _ = coeffs_via_derivs(v)
        deg = max((sum(a) for a in D if D[a] != 0), default=0)
        gen_degs.append(deg)
    rep["C6"] = {"degs": gen_degs}

    p = out("finiten", "r1323_validation.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, ensure_ascii=False, indent=1, default=str)
    print("C1 transfer==brute:", n_ok, "/", n_tot)
    print("C2 factorizations:", rep["C2"])
    print("C3 merge identity:", rep["C3"])
    print("C4 realizable degs:", rep["C4"]["degs"])
    print("C5 family:", [(f["m"], f["X"], f["viol"]) for f in rep["C5"]])
    print("C6 generic degs:", rep["C6"]["degs"])
    print("saved:", p)


if __name__ == "__main__":
    main()
