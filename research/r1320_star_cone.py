# -*- coding: utf-8 -*-
"""R1320: star-insertion sign law -- state-level audit, factorization identities,
adversarial cone tests.

Conventions (same as research/r1293_k4m_transfer.py):
    distinguished vertices {0,1,2,3}; e0 = (0,2); terminals (a,b) = (1,3).
    state vector v in R^30: (partition pi of {0,1,2,3} in F, eps = 1[e0 in F]).
    X(N,e0) = A1*B0 - A0*B1  (A = 1~3 false, B = 1~3 true, s = [e0 in F]).
    hub/star map  v -> v'  by adding a new vertex z with spokes to a subset
    T of {0,1,2,3}: choose S subset of T with <=1 vertex per pi-block,
    merge blocks met by S, multiply prod_{i in S} x_i.

Questions (gates):
  G1  transfer(4-spoke) == brute force, random networks, exact.
  G2  T={a,b}={1,3} factorization: X' == (1+x+y)^2 X  (network level).
  G3  T={u,v}={0,2} factorization: X' == (1+x+y)^2 X ?; record correction
      terms E1, E2 and cross-class identity status a3^s, G^s.
  G4  4-spoke: sign preservation X<=0 => X'<=0; adversarial search over x
      on real states; also degree check of Q(A(x)v) in x (expect deg<=4).
  G5  generic-state violation search (states not necessarily realizable):
      find v with X(v)<=0 and X(A(x)v)>0.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1292_digon_gate import X_value, forest_masks_and_conn  # noqa: E402
from research.r1293_k4m_transfer import (  # noqa: E402
    PARTS, PIDX, SUBSETS4, st2, merge_blocks, canon,
    apply_hub2, extract_X2,
)

import numpy as np  # noqa: E402


# ---------------- state extraction ----------------
def classify_pi(pi):
    """(uv merged?, ab merged?, cross?) for partition tuple pi over (0,1,2,3)."""
    uv = (pi[0] == pi[2])
    ab = (pi[1] == pi[3])
    cross = (pi[1] == pi[0] and pi[3] == pi[2]) or (pi[1] == pi[2] and pi[3] == pi[0])
    return uv, ab, cross


FLAGS = {p: classify_pi(p) for p in PARTS}


def to3(edges):
    return [(u, v, 1) for (u, v) in edges]


def state_of(nv, edges, e_idx, weights):
    """Exact state vector (list of 30). weights: list of ints/Fractions."""
    masks = forest_masks_and_conn(nv, to3(edges))
    v = [0] * 30
    for mask in masks:
        w = Fraction(1)
        for i in range(len(edges)):
            if mask >> i & 1:
                w *= weights[i]
        parent = list(range(nv))

        def find(u):
            while parent[u] != u:
                u = parent[u]
            return u

        for i in range(len(edges)):
            if mask >> i & 1:
                u0, v0 = edges[i][0], edges[i][1]
                ru, rv = find(u0), find(v0)
                if ru != rv:
                    parent[ru] = rv
        comp = tuple(find(i) for i in range(4))
        pi = canon(comp)
        eps = (mask >> e_idx) & 1
        v[st2(pi, eps)] += w
    return v


def X_of_state(v):
    A = [0, 0]
    B = [0, 0]
    for idx, val in enumerate(v):
        if val == 0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        _uv, ab, _c = FLAGS[pi]
        if ab:
            B[eps] += val
        else:
            A[eps] += val
    return A[1] * B[0] - A[0] * B[1]


def aggregates(v):
    """(A,B,a3,G) per class, from state."""
    A = [0, 0]
    B = [0, 0]
    a3 = [0, 0]
    G = [0, 0]
    for idx, val in enumerate(v):
        if val == 0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        uv, ab, cross = FLAGS[pi]
        if ab:
            B[eps] += val
        else:
            A[eps] += val
        if not uv and not ab and not cross:
            a3[eps] += val
        if not uv and (ab or cross):
            G[eps] += val
    return A, B, a3, G


def state_at(v, xs):
    """v: state (ints Fractions or floats); xs: 4 spoke weights; returns state."""
    xs = list(xs)
    nv = [0] * 30
    for idx, val in enumerate(v):
        if val == 0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        for S in SUBSETS4:
            blocks = [pi[i] for i in S]
            if len(set(blocks)) != len(blocks):
                continue
            pi2 = merge_blocks(pi, S)
            wgt = 1
            for i in S:
                wgt = wgt * xs[i]
            nv[st2(pi2, eps)] += val * wgt
    return nv


def transfer_X(v, xs):
    return X_of_state(state_at(v, xs))


# ---------------- float versions for search ----------------
def state_at_f(v, xs):
    nv = [0.0] * 30
    for idx, val in enumerate(v):
        if val == 0.0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        for S in SUBSETS4:
            blocks = [pi[i] for i in S]
            if len(set(blocks)) != len(blocks):
                continue
            pi2 = merge_blocks(pi, S)
            wgt = 1.0
            for i in S:
                wgt *= xs[i]
            nv[st2(pi2, eps)] += val * wgt
    return nv


def X_of_state_f(v):
    A = [0.0, 0.0]
    B = [0.0, 0.0]
    for idx, val in enumerate(v):
        if val == 0.0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        _uv, ab, _c = FLAGS[pi]
        if ab:
            B[eps] += val
        else:
            A[eps] += val
    return A[1] * B[0] - A[0] * B[1]


# ---------------- random network generator ----------------
def rand_network(rng, nv_extra, p_edge, weighted=True, maxw=6):
    """nv = 4 + nv_extra; vertices 0,1,2,3 + extras; e0=(0,2) forced.
    Returns (nv, edges, e_idx, weights, terminals=(1,3))."""
    nv = 4 + nv_extra
    edges = [(0, 2)]  # e0
    for i in range(nv):
        for j in range(i + 1, nv):
            if (i, j) == (0, 2):
                continue
            if rng.random() < p_edge:
                edges.append((i, j))
    e_idx = 0
    if weighted:
        weights = [Fraction(rng.randint(1, maxw)) for _ in range(len(edges))]
    else:
        weights = [Fraction(1)] * len(edges)
    return nv, edges, e_idx, weights


def star_edges(edges, nv, targets):
    """append a new vertex z = nv with spokes to targets; returns edges2, base."""
    e2 = list(edges) + [(t, nv) for t in targets]
    return e2


# ---------------- gates ----------------
def gate1(rng, nrep=6):
    """4-spoke transfer == brute on random networks (exact)."""
    rows = []
    ok = True
    for rep in range(nrep):
        nve = rng.choice([0, 1, 2])
        nv, edges, e_idx, wts = rand_network(rng, nve, 0.6)
        if len(edges) > 11:
            continue
        v = state_of(nv, edges, e_idx, wts)
        xs = [Fraction(rng.randint(1, 5)) for _ in range(4)]
        xt = transfer_X(v, xs)
        # brute:  X(N + z{0,1,2,3}, e0)
        e2 = star_edges(edges, nv, [0, 1, 2, 3])
        w2 = list(wts) + list(xs)
        cache = forest_masks_and_conn(nv + 1, to3(e2))
        xb = X_value(nv + 1, to3(e2), e_idx, 1, 3, w2, cache)
        good = (xt == xb)
        ok = ok and good
        rows.append({"rep": rep, "nv": nv, "m": len(edges),
                     "transfer": str(xt), "brute": str(xb), "ok": bool(good)})
    return ok, rows


def gate2(rng, nrep=8):
    """T={1,3}: X' == (1+x+y)^2 X  (exact, rational weights)."""
    rows = []
    ok = True
    for rep in range(nrep):
        nve = rng.choice([0, 1, 2])
        nv, edges, e_idx, wts = rand_network(rng, nve, 0.55)
        if len(edges) > 10:
            continue
        x = Fraction(rng.randint(1, 4))
        y = Fraction(rng.randint(1, 4))
        e2 = star_edges(edges, nv, [1, 3])
        w2 = list(wts) + [x, y]
        cache = forest_masks_and_conn(nv + 1, to3(e2))
        xb = X_value(nv + 1, to3(e2), e_idx, 1, 3, w2, cache)
        x0 = X_value(nv, to3(edges), e_idx, 1, 3, wts, forest_masks_and_conn(nv, to3(edges)))
        pred = (1 + x + y) ** 2 * x0
        good = (xb == pred)
        ok = ok and good
        rows.append({"rep": rep, "nv": nv, "X": str(x0), "Xp": str(xb),
                     "pred": str(pred), "ok": bool(good)})
    return ok, rows


def gate3(rng, nrep=8):
    """T={0,2}: X' == (1+x+y)^2 X ?  plus E1,E2 status."""
    rows = []
    ok = True
    okE = True
    for rep in range(nrep):
        nve = rng.choice([0, 1, 2])
        nv, edges, e_idx, wts = rand_network(rng, nve, 0.55)
        if len(edges) > 10:
            continue
        x = Fraction(rng.randint(1, 4))
        y = Fraction(rng.randint(1, 4))
        e2 = star_edges(edges, nv, [0, 2])
        w2 = list(wts) + [x, y]
        cache = forest_masks_and_conn(nv + 1, to3(e2))
        xb = X_value(nv + 1, to3(e2), e_idx, 1, 3, w2, cache)
        x0 = X_value(nv, to3(edges), e_idx, 1, 3, wts, forest_masks_and_conn(nv, to3(edges)))
        pred = (1 + x + y) ** 2 * x0
        good = (xb == pred)
        ok = ok and good
        v = state_of(nv, edges, e_idx, wts)
        A, B, a3, G = aggregates(v)
        E1 = a3[1] * B[0] + A[1] * G[0] - a3[0] * B[1] - A[0] * G[1]
        E2 = a3[1] * G[0] - a3[0] * G[1]
        okE = okE and (E1 == 0 and E2 == 0)
        rows.append({"rep": rep, "nv": nv, "X": str(x0), "Xp": str(xb),
                     "pred": str(pred), "ok": bool(good),
                     "E1": str(E1), "E2": str(E2),
                     "a3": [str(t) for t in a3], "G": [str(t) for t in G],
                     "A": [str(t) for t in A], "B": [str(t) for t in B]})
    return ok, okE, rows


def gate4(rng, nrep=6, seed=13201):
    """4-spoke: degree check + adversarial sign search on real states."""
    import scipy.optimize as so
    rows = []
    worst_all = None
    nviol = 0
    for rep in range(nrep):
        nve = rng.choice([1, 2, 3])
        nv, edges, e_idx, wts = rand_network(rng, nve, 0.5, maxw=4)
        if len(edges) > 10:
            continue
        v = [float(t) for t in state_of(nv, edges, e_idx, wts)]
        x0 = X_of_state_f(v)
        # adversarial over log x in [-8, 8]^4
        def negobj(t):
            xs = [np.exp(tt) for tt in t]
            return -X_of_state_f(state_at_f(v, xs))

        res = so.differential_evolution(
            negobj, [(-8, 8)] * 4, seed=seed + rep, maxiter=120, tol=1e-10,
            polish=True)
        worst = -res.fun
        worst_all = worst if worst_all is None else max(worst_all, worst)
        xbest = [float(np.exp(t)) for t in res.x]
        row = {"rep": rep, "nv": nv, "m": len(edges), "X": x0,
               "max_Xp": worst, "xbest": xbest,
               "edges": [[int(a), int(b)] for (a, b) in edges],
               "wts": [str(t) for t in wts]}
        if x0 <= 0 and worst > 1e-9 * max(1.0, abs(x0)):
            nviol += 1
            # exact rational recheck at the (rounded) numeric maximizer
            xr = [Fraction(str(round(xi, 6))) for xi in xbest]
            v_ex = state_of(nv, edges, e_idx, wts)
            xp_ex = transfer_X(v_ex, xr)
            x0_ex = X_of_state(v_ex)
            row["exact_recheck"] = {"xr": [str(t) for t in xr],
                                    "X": str(x0_ex), "Xp": str(xp_ex),
                                    "Xp_positive": bool(xp_ex > 0)}
        rows.append(row)
    return rows, worst_all, nviol


def gate5(rng, nrep=200, seed=13202):
    """Generic states (both classes random nonneg): violation search."""
    import scipy.optimize as so
    rng2 = random.Random(seed)
    best = None
    nviol = 0
    for rep in range(nrep):
        v = [0.0] * 30
        for s in (0, 1):
            for k in range(15):
                if rng2.random() < 0.5:
                    v[st2(PARTS[k], s)] = rng2.random() ** 2 * 3
        # enforce consistency eps=1 => pi merges 0 and 2
        for k in range(15):
            if not (PARTS[k][0] == PARTS[k][2]):
                v[st2(PARTS[k], 1)] = 0.0
        x0 = X_of_state_f(v)
        if x0 > 0:  # make it <= 0 by swapping classes
            for k in range(15):
                i0, i1 = st2(PARTS[k], 0), st2(PARTS[k], 1)
                v[i0], v[i1] = v[i1], v[i0]
            # re-enforce consistency
            for k in range(15):
                if not (PARTS[k][0] == PARTS[k][2]):
                    v[st2(PARTS[k], 1)] = 0.0
            x0 = X_of_state_f(v)
        if x0 > 1e-12:
            continue

        def negobj(t):
            xs = [np.exp(tt) for tt in t]
            return -X_of_state_f(state_at_f(v, xs))

        res = so.differential_evolution(
            negobj, [(-6, 6)] * 4, seed=seed + rep, maxiter=80, tol=1e-9)
        worst = -res.fun
        if worst > 0:
            nviol += 1
        if best is None or worst > best[0]:
            best = (worst, x0, list(v), [float(np.exp(t)) for t in res.x])
    return best, nviol


def main():
    rng = random.Random(13200)
    print("G1: 4-spoke transfer vs brute ...", flush=True)
    ok1, rows1 = gate1(rng)
    print("G1:", "PASS" if ok1 else "FAIL", flush=True)
    for r in rows1:
        if not r["ok"]:
            print("  FAIL:", r, flush=True)

    print("G2: T={1,3} factorization ...", flush=True)
    ok2, rows2 = gate2(rng)
    print("G2:", "PASS" if ok2 else "FAIL", flush=True)
    for r in rows2:
        if not r["ok"]:
            print("  FAIL:", r, flush=True)

    print("G3: T={0,2} factorization + E1/E2 ...", flush=True)
    ok3, okE3, rows3 = gate3(rng)
    print("G3 factor:", "PASS" if ok3 else "FAIL",
          "| E1=E2=0:", "PASS" if okE3 else "FAIL", flush=True)
    for r in rows3[:4]:
        print("   ", r["nv"], "E1=", r["E1"], "E2=", r["E2"], flush=True)
    if not ok3:
        for r in rows3:
            if not r["ok"]:
                print("  FFAIL:", r, flush=True)

    print("G4: 4-spoke adversarial sign search on real states ...", flush=True)
    rows4, worst4, nviol4 = gate4(rng)
    print("G4: violations =", nviol4, " worst Xp =", worst4, flush=True)

    print("G5: generic-state violation search ...", flush=True)
    best5, nviol5 = gate5(rng)
    print("G5: violations =", nviol5, flush=True)
    if best5 is not None:
        print("   best (worst Xp, X, v-support, x):", best5[0], best5[1], flush=True)
        sup = [(PARTS[i >> 1], i & 1, best5[2][i])
               for i in range(30) if best5[2][i] != 0.0]
        print("   support:", sup, flush=True)
        print("   xbest:", best5[3], flush=True)

    data = {
        "gate1": {"pass": bool(ok1), "rows": rows1},
        "gate2": {"pass": bool(ok2), "rows": rows2},
        "gate3": {"pass": bool(ok3), "E_zero": bool(okE3), "rows": rows3},
        "gate4": {"rows": rows4, "worst_Xp": worst4, "nviol": nviol4},
        "gate5": {"nviol": nviol5,
                  "best": None if best5 is None else {
                      "worst_Xp": best5[0], "X": best5[1],
                      "support": [[list(PARTS[i >> 1]), i & 1, best5[2][i]]
                                  for i in range(30) if best5[2][i] != 0.0],
                      "xbest": best5[3]}},
    }
    p = out("finiten", "r1320_star_cone.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1, default=str)
    print("saved:", p, flush=True)


if __name__ == "__main__":
    main()
