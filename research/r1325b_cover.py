# -*- coding: utf-8 -*-
"""R1325b: minimal cover of the B-set by mined quadratic inequalities, and
the decisive test: does {P<=0, merge-cone, u(sep)>=1, cover inequalities}
admit star-invariance violations?

Steps:
 1. Re-validate top candidates on 300 realizable samples (exact).
 2. Greedy set cover of B by survivors.
 3. New bad search under the cover constraints; exact adversarial check.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, st2, merge_blocks  # noqa: E402
from research.r1320_star_cone import (  # noqa: E402
    X_of_state, state_at, state_of, state_at_f, X_of_state_f,
)
import numpy as np  # noqa: E402
import scipy.optimize as so  # noqa: E402

from research.r1325_mine import N02_list, P_of15, embed, gen_realizable


def Fval(form, u):
    i, j, k, l = form
    return u[i] * u[j] - u[k] * u[l]


def gen_bad(rng, n_want, seed):
    B = []
    tries = 0
    while len(B) < n_want and tries < 4000:
        tries += 1
        u = [Fraction(rng.randint(0, 3)) for _ in range(15)]
        u[PARTS.index((0, 1, 2, 3))] = Fraction(rng.randint(1, 3))
        w = Fraction(rng.randint(1, 3))
        v = embed(u, w)
        X0 = X_of_state(v)
        if X0 > 0:
            continue
        vf = [float(t) for t in v]

        def negobj(t):
            return -X_of_state_f(state_at_f(vf, [np.exp(tt) for tt in t]))

        res = so.differential_evolution(negobj, [(-6, 6)] * 4,
                                        seed=rng.randint(0, 10 ** 6),
                                        maxiter=60, tol=1e-9)
        if -res.fun > 0:
            xs = [Fraction(str(round(float(np.exp(t)), 6))) for t in res.x]
            xex = X_of_state(state_at(v, xs))
            if xex > 0:
                B.append({"u": u, "w": w, "Xp": str(xex)})
    return B, tries


def main():
    rng = random.Random(13253)
    # rebuild A, B; re-derive survivors with the same mining rule
    Aset = gen_realizable(rng, 120)
    Au = [a["u"] for a in Aset]
    Bset, tries = gen_bad(rng, 60, seed=99)
    Bu = [b["u"] for b in Bset]
    print("A:", len(Au), "B:", len(Bu), flush=True)

    pairs = [(i, j) for i in range(15) for j in range(i, 15)]
    survivors = []
    for (i, j), (k, l) in itertools.combinations_with_replacement(pairs, 2):
        if (i, j) == (k, l):
            continue
        form = (i, j, k, l)
        av = [Fval(form, u) for u in Au]
        pos = any(x > 0 for x in av)
        neg = any(x < 0 for x in av)
        if pos and neg:
            continue
        if not pos and not neg:
            continue  # identically zero on A: no hit this run
        sign = 1 if pos else -1
        bv = [Fval(form, u) for u in Bu]
        vios = sum(1 for x in bv if sign * x < 0)
        if vios > 0:
            survivors.append((form, sign, vios))
    print("survivors:", len(survivors), flush=True)

    # greedy cover of B (index sets)
    Bsatisfy = []  # for each survivor: set of B-indices it violates
    for (form, sign, _v) in survivors:
        S = set(idx for idx, u in enumerate(Bu) if sign * Fval(form, u) < 0)
        Bsatisfy.append(S)
    uncovered = set(range(len(Bu)))
    cover = []
    while uncovered:
        best = max(range(len(survivors)), key=lambda t: len(Bsatisfy[t] & uncovered))
        gain = Bsatisfy[best] & uncovered
        if not gain:
            break
        cover.append((survivors[best][0], survivors[best][1], len(gain)))
        uncovered -= gain
    print("cover size:", len(cover), " leftover B:", len(uncovered), flush=True)
    for c in cover:
        i, j, k, l = c[0]
        print("   cover: sign%+d" % c[1], PARTS[i], PARTS[j], "vs", PARTS[k], PARTS[l],
              " covers", c[2], flush=True)

    # validate cover inequalities on many realizable samples (already in A by
    # construction; print min margins)
    for (form, sign, _g) in cover:
        mn = min(sign * Fval(form, u) for u in Au)
        print("   min sign*F on A:", str(mn), flush=True)

    # decisive test: new candidates satisfying cover constraints
    rng2 = random.Random(13254)
    n_new_viol = 0
    n_acc = 0
    tries = 0
    while n_acc < 40 and tries < 20000:
        tries += 1
        u = [Fraction(rng2.randint(0, 3)) for _ in range(15)]
        u[PARTS.index((0, 1, 2, 3))] = Fraction(rng2.randint(1, 3))
        if P_of15(u) > 0:
            continue
        if any(sign * Fval(form, u) < 0 for (form, sign, _g) in cover):
            continue
        w = Fraction(rng2.randint(1, 3))
        v = embed(u, w)
        X0 = X_of_state(v)
        if X0 > 0:
            continue
        n_acc += 1
        vf = [float(t) for t in v]

        def negobj(t):
            return -X_of_state_f(state_at_f(vf, [np.exp(tt) for tt in t]))

        found = False
        for s in range(2):
            res = so.differential_evolution(negobj, [(-6, 6)] * 4,
                                            seed=1000 + s, maxiter=60, tol=1e-9)
            if -res.fun > 0:
                xs = [Fraction(str(round(float(np.exp(t)), 6))) for t in res.x]
                xex = X_of_state(state_at(v, xs))
                if xex > 0:
                    found = True
                    if n_new_viol < 5:
                        print("COVER-VIOL:", "X=", X0, "Xp=", xex, flush=True)
                    break
        if found:
            n_new_viol += 1
    print("accepted candidates:", n_acc, " cover-constrained violations:", n_new_viol,
          " trials:", tries, flush=True)
    p = out("finiten", "r1325b_cover.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"cover": [{"form": list(c[0]), "sign": c[1], "gain": c[2]}
                             for c in cover],
                   "n_survivors": len(survivors),
                   "n_acc": n_acc, "n_new_viol": n_new_viol},
                  fh, ensure_ascii=False, indent=1)
    print("saved:", p)


if __name__ == "__main__":
    main()
