# -*- coding: utf-8 -*-
"""R1325: invariant mining for the reduced (15-dim) star-invariance problem.

Sets:
  A = realizable 15-dim states u (states of random networks, exact Fractions);
  B = violating states (merge-cone + u(sep)>=1, P(u)<=0, verified P(A(x)u)>0).
Mining:
  (a) coordinate ranges;
  (b) sign-definiteness of quadratic forms u_i u_j - u_k u_l on A (all >=0 or
      all <=0 with some strict) and whether B violates them;
  (c) report survivors.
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
from research.r1320_star_cone import X_of_state, state_at, state_of, star_edges, to3  # noqa: E402

import numpy as np  # noqa: E402
import scipy.optimize as so  # noqa: E402


def N02_list(w):
    out_ = [0] * 15
    for k in range(15):
        pi = PARTS[k]
        if pi[0] == pi[2]:
            continue
        pi2 = merge_blocks(pi, (0, 2))
        out_[PARTS.index(pi2)] += w[k]
    return out_


def P_of15(u):
    A = B = a3 = G = 0
    for k in range(15):
        pi = PARTS[k]
        uv = (pi[0] == pi[2])
        ab = (pi[1] == pi[3])
        cross = ((pi[1] == pi[0] and pi[3] == pi[2]) or
                 (pi[1] == pi[2] and pi[3] == pi[0]))
        val = u[k]
        if ab:
            B += val
        else:
            A += val
        if (not uv) and (not ab) and (not cross):
            a3 += val
        if (not uv) and (ab or cross):
            G += val
    return a3 * B - A * G


def u_of_network(nv, edges, e_idx, wts):
    v = state_of(nv, edges, e_idx, wts)
    return [v[st2(PARTS[k], 0)] for k in range(15)]


def gen_realizable(rng, n=60):
    A = []
    while len(A) < n:
        nve = rng.choice([0, 1, 2, 3])
        nv = 4 + nve
        edges = []
        p = rng.choice([0.35, 0.5, 0.65])
        for i in range(nv):
            for j in range(i + 1, nv):
                if rng.random() < p:
                    edges.append((i, j))
        # ensure edge (0,2) exists? not needed for 15-state; any network ok
        if len(edges) > 10:
            continue
        wts = [Fraction(rng.randint(1, 3)) for _ in range(len(edges))]
        # epsilon0-part = state of the network with edge #0 deleted; a
        # realizable 15-dim state (any network's state is fine for sampling).
        u = u_of_network(nv, edges, 0, wts)
        A.append({"u": u, "nv": nv, "m": len(edges)})
    return A


def embed(u, w):
    v1 = N02_list(u)
    v = [Fraction(0)] * 30
    for k in range(15):
        v[st2(PARTS[k], 0)] = u[k]
        v[st2(PARTS[k], 1)] = w * v1[k]
    return v


def gen_bad(rng, n_want=60, seed=13251):
    B = []
    tries = 0
    from research.r1320_star_cone import state_at_f, X_of_state_f
    while len(B) < n_want and tries < 1500:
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
                B.append({"u": u, "w": w, "X": str(X0), "Xp": str(xex)})
    return B, tries


def main():
    rng = random.Random(13252)
    Aset = gen_realizable(rng, 60)
    Bset, tries = gen_bad(rng, 60)
    print("realizable:", len(Aset), " bad:", len(Bset), " bad_tries:", tries, flush=True)

    Au = [a["u"] for a in Aset]
    Bu = [b["u"] for b in Bset]

    # (a) coordinate ranges
    lines = []
    for k in range(15):
        av = [float(u[k]) for u in Au]
        bv = [float(u[k]) for u in Bu]
        lines.append({"k": k, "pi": list(PARTS[k]),
                      "A_min": min(av), "A_max": max(av),
                      "B_min": min(bv), "B_max": max(bv)})

    # (b) quadratic forms ui*uj - uk*ul: sign-definite on A? violated on B?
    pairs = [(i, j) for i in range(15) for j in range(i, 15)]
    survivors = []
    for (i, j), (k, l) in itertools.combinations_with_replacement(pairs, 2):
        if (i, j) == (k, l):
            continue
        def F(u):
            return u[i] * u[j] - u[k] * u[l]
        av = [F(u) for u in Au]
        pos = any(x > 0 for x in av)
        neg = any(x < 0 for x in av)
        if pos and neg:
            continue  # not sign-definite on A
        sign = 1 if pos else (-1 if neg else 0)
        if sign == 0:
            # identically zero on A: check B
            bv = [F(u) for u in Bu]
            if any(x != 0 for x in bv):
                survivors.append({"type": "A-zero", "form": (i, j, k, l),
                                  "B_nonzero": sum(1 for x in bv if x != 0)})
            continue
        # sign-definite with strict; check whether B has violations
        bv = [F(u) for u in Bu]
        vios = sum(1 for x in bv if sign * x < 0)
        zeros = sum(1 for x in bv if x == 0)
        if vios > 0:
            survivors.append({"type": "A-sign(%+d)" % sign, "form": (i, j, k, l),
                              "B_viol": vios, "B_zero": zeros})
    print("survivor candidates:", len(survivors), flush=True)
    # keep strongest: A-zero type first, then sign-definite with many B viol
    az = [s for s in survivors if s["type"] == "A-zero"]
    print("A-zero candidates:", len(az), flush=True)
    for s in az[:20]:
        i, j, k, l = s["form"]
        print("  A-zero:", PARTS[i], PARTS[j], "-", PARTS[k], PARTS[l],
              "| B_nonzero:", s["B_nonzero"], flush=True)
    az2 = sorted([s for s in survivors if s["type"] != "A-zero"],
                 key=lambda s: -s["B_viol"])
    for s in az2[:15]:
        i, j, k, l = s["form"]
        print("  cand", s["type"], PARTS[i], PARTS[j], "-", PARTS[k], PARTS[l],
              "| B_viol:", s["B_viol"], "/", len(Bset), flush=True)

    p = out("finiten", "r1325_mine.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"coord_ranges": lines,
                   "survivors": [{"type": s["type"], "form": list(s["form"]),
                                  **{k: v for k, v in s.items()
                                     if k not in ("type", "form")}}
                                 for s in survivors[:400]],
                   "nsurv": len(survivors)},
                  fh, ensure_ascii=False, indent=1, default=str)
    print("saved:", p)


if __name__ == "__main__":
    main()
