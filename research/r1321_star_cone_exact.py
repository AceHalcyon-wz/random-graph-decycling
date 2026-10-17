# -*- coding: utf-8 -*-
"""R1321: exact-arithmetic adversarial search for the star-insertion cone.

Protocol (D-121 compliant: no float sign decisions):
  1. phantom audit: reproduce the R1320 phantom case exactly (symbolic poly).
  2. generic-state search: small-integer states (consistent subspace:
     eps=1 supported on pi with 0~2 merged); float prescreen via DE, then
     EXACT rational verification in a shrinking neighborhood of the maximizer.
  3. family states v_m = state of K_{4,m}+e0 (built by transfer, exact
     Fractions): exact adversarial max of X'(x) for the m -> m+1 hub step.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import (  # noqa: E402
    PARTS, PIDX, SUBSETS4, st2, merge_blocks, canon, initial2,
)
from research.r1320_star_cone import (  # noqa: E402
    X_of_state, X_of_state_f, state_at, state_at_f, state_of, to3, FLAGS,
)

import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402


def transfer_X_exact(v, xs):
    xs = [Fraction(t) for t in xs]
    return X_of_state(state_at(v, xs))


def nsupport(v):
    return sum(1 for t in v if t != 0)


def consistent(v):
    for k in range(15):
        if v[st2(PARTS[k], 1)] != 0 and not (PARTS[k][0] == PARTS[k][2]):
            return False
    return True


def rand_int_state(rng, maxentry=3, sparsity=0.55):
    v = [0] * 30
    for s in (0, 1):
        for k in range(15):
            if not (s == 1 and not (PARTS[k][0] == PARTS[k][2])):
                if rng.random() < sparsity:
                    v[st2(PARTS[k], s)] = rng.randint(1, maxentry)
    return v


def swap_to_nonpos(v):
    if X_of_state(v) > 0:
        for k in range(15):
            i0, i1 = st2(PARTS[k], 0), st2(PARTS[k], 1)
            v[i0], v[i1] = v[i1], v[i0]
        for k in range(15):
            if not (PARTS[k][0] == PARTS[k][2]):
                v[st2(PARTS[k], 1)] = 0
    return v


def exact_max_x(v, xstart=None, n_rounds=8, per_round=180, seed=0, spread=1.3):
    """Adversarial (max of X') over x>=0 in exact arithmetic.
    Float DE to locate basin; then exact rational local search."""
    import scipy.optimize as so
    vf = [float(t) for t in v]

    def negobj(t):
        return -X_of_state_f(state_at_f(vf, [np.exp(tt) for tt in t]))

    res = so.differential_evolution(
        negobj, [(-5.5, 5.5)] * 4, seed=seed, maxiter=90, tol=1e-9)
    best_x = [float(np.exp(t)) for t in res.x]
    # exact local search around the basin
    rng = random.Random(seed)
    best = None
    center = list(best_x)
    for rnd in range(n_rounds):
        for _ in range(per_round):
            xs = [Fraction(str(round(max(1e-9, cx * (1 + spread * (rng.random() - 0.5) ** 2 * (1 if rng.random() < 0.5 else -1))), 9))).limit_denominator(10 ** 7)
                  for cx in center]
            val = transfer_X_exact(v, xs)
            if best is None or val > best[0]:
                best = (val, xs)
        center = [float(t) for t in best[1]]
    return best, float(-res.fun)


def main():
    rng = random.Random(13210)

    # ---- 1. phantom audit: rep3 of R1320 ----
    edges = [(0, 2), (0, 4), (1, 3), (2, 4)]
    wts = [Fraction(3), Fraction(4), Fraction(4), Fraction(3)]
    v3 = state_of(5, edges, 0, wts)
    x0, x1, x2, x3 = sp.symbols("x0:4", positive=True)
    vsym = [sp.Integer(t) for t in v3]
    polys = state_at(vsym, [x0, x1, x2, x3])
    A = [0, 0]
    B = [0, 0]
    for idx, val in enumerate(polys):
        if val == 0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        ab = (pi[1] == pi[3])
        if ab:
            B[eps] += val
        else:
            A[eps] += val
    P = sp.expand(A[1] * B[0] - A[0] * B[1])
    phantom = {"X0": str(X_of_state(v3)), "Xp_poly": str(P),
               "is_zero_poly": sp.simplify(P) == 0}

    # ---- 2. generic-state exact search ----
    gen_rows = []
    n_gen_viol = 0
    gen_examples = []
    for rep in range(120):
        v = rand_int_state(rng, maxentry=rng.choice([1, 2, 3]),
                           sparsity=rng.choice([0.35, 0.5, 0.7]))
        if not consistent(v):
            continue
        v = swap_to_nonpos(v)
        X0 = X_of_state(v)
        if X0 > 0:
            continue
        best, _fl = exact_max_x(v, seed=rep)
        if best is not None and best[0] > 0:
            n_gen_viol += 1
            if len(gen_examples) < 6:
                gen_examples.append({
                    "support": [[list(PARTS[i >> 1]), i & 1, str(v[i])]
                                for i in range(30) if v[i] != 0],
                    "X": str(X0), "Xp_max": str(best[0]),
                    "x": [str(t) for t in best[1]]})
        gen_rows.append({"rep": rep, "X": str(X0),
                         "Xp_max": str(best[0]) if best else None,
                         "viol": bool(best and best[0] > 0)})
        if rep % 20 == 0:
            print("  generic rep", rep, "viol so far", n_gen_viol, flush=True)

    # ---- 3. family states exact search ----
    fam_rows = []
    n_fam_viol = 0
    w_rng = random.Random(13211)
    for m in (1, 2, 3):
        for trial in range(4):
            w_e0 = Fraction(w_rng.randint(1, 4))
            v = [Fraction(0)] * 30
            v[st2(canon((0, 1, 2, 3)), 0)] = Fraction(1)
            v[st2(canon((0, 1, 0, 2)), 1)] = w_e0
            for h in range(m):
                xs = [Fraction(w_rng.randint(1, 5)) for _ in range(4)]
                v = state_at(v, xs)
            X0 = X_of_state(v)
            # one more hub step, adversarial
            best, _fl = exact_max_x(v, seed=1000 + 10 * m + trial)
            if best is not None and best[0] > 0:
                n_fam_viol += 1
            fam_rows.append({"m": m, "trial": trial, "X": str(X0),
                             "Xp_max": str(best[0]) if best else None,
                             "x": [str(t) for t in best[1]] if best else None,
                             "viol": bool(best and best[0] > 0)})
            print("  family m=", m, "trial", trial, "X=", X0,
                  "max Xp=", best[0] if best else None, flush=True)

    data = {"phantom_audit": phantom,
            "generic": {"nviol": n_gen_viol, "examples": gen_examples,
                        "rows": gen_rows},
            "family": {"nviol": n_fam_viol, "rows": fam_rows}}
    p = out("finiten", "r1321_star_cone_exact.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1, default=str)
    print("saved:", p)
    print("SUMMARY: generic viol", n_gen_viol, "/ family viol", n_fam_viol)


if __name__ == "__main__":
    main()
