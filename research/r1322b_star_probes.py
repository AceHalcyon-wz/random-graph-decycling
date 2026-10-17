# -*- coding: utf-8 -*-
"""R1322b: structure probes for the 4-spoke star on realizable states.

(a) degree of X'(x0..x3) for random real networks (symbolic) -- is it <=4?
(b) cross-pair stars {u,a},{u,b},{v,a},{v,b}: sign law on random networks?
(c) minimal violating states (small support, entries 1): exact adversarial.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, PIDX, st2, canon, SUBSETS4  # noqa: E402
from research.r1320_star_cone import (  # noqa: E402
    X_of_state, state_at, state_of, star_edges, FLAGS,
)
import sympy as sp  # noqa: E402


def Xp_sym(v, xs):
    vs = [sp.Integer(t) for t in v] if not isinstance(v[0], sp.Expr) else v
    st = state_at(vs, xs)
    A = [0, 0]
    B = [0, 0]
    for idx, val in enumerate(st):
        if val == 0:
            continue
        pi = PARTS[idx >> 1]
        eps = idx & 1
        ab = (pi[1] == pi[3])
        if ab:
            B[eps] += val
        else:
            A[eps] += val
    return sp.expand(A[1] * B[0] - A[0] * B[1])


def rand_net(rng, nve, p):
    nv = 4 + nve
    edges = [(0, 2)]
    for i in range(nv):
        for j in range(i + 1, nv):
            if (i, j) != (0, 2) and rng.random() < p:
                edges.append((i, j))
    wts = [Fraction(rng.randint(1, 3)) for _ in range(len(edges))]
    return nv, edges, wts


def probe_degree(rng, nrep=10):
    x0, x1, x2, x3 = sp.symbols("x0:4", positive=True)
    xs = [x0, x1, x2, x3]
    rows = []
    for rep in range(nrep):
        nv, edges, wts = rand_net(rng, rng.choice([1, 2]), 0.5)
        if len(edges) > 9:
            continue
        v = state_of(nv, edges, 0, wts)
        P = Xp_sym(v, xs)
        pol = sp.Poly(P, x0, x1, x2, x3)
        deg = pol.total_degree()
        rows.append({"rep": rep, "m": len(edges), "deg": deg,
                     "nterms": len(pol.terms())})
        print("deg probe nv", nv, "m", len(edges), "deg", deg, flush=True)
    return rows


def probe_crosspair(rng, nrep=40):
    """X(N + z{i,j}) sign vs X(N): exact float (Fraction) values, and
    exact rational adversarial search for the pairs {0,1}."""
    import scipy.optimize as so
    import numpy as np
    from research.r1320_star_cone import state_at_f, X_of_state_f
    out_rows = []
    n_viol = 0
    for rep in range(nrep):
        nv, edges, wts = rand_net(rng, rng.choice([1, 2]), 0.45)
        if len(edges) > 9:
            continue
        v = state_of(nv, edges, 0, wts)
        X0 = X_of_state(v)
        if X0 > 0:
            continue
        for pair in [(0, 1), (0, 3), (2, 1), (2, 3)]:
            # map pair to spoke subset for the transfer: indices are 0..3
            S = list(pair)
            vf = [float(t) for t in v]

            def negobj(t, S=S):
                xs = [0.0] * 4
                for i, si in enumerate(S):
                    xs[si] = np.exp(t[i])
                return -X_of_state_f(state_at_f(vf, xs))

            res = so.differential_evolution(
                negobj, [(-6, 6)] * len(S), seed=rep * 10 + pair[0],
                maxiter=70, tol=1e-9)
            worst = -res.fun
            # exact check at rationalized point
            xs = [Fraction(0)] * 4
            for i, si in enumerate(S):
                xs[si] = Fraction(str(round(float(np.exp(res.x[i])), 6)))
            x_ex = X_of_state(state_at(v, xs))
            viol = (x_ex > 0)
            if viol:
                n_viol += 1
            out_rows.append({"rep": rep, "pair": list(pair), "X": str(X0),
                             "max_float": worst, "x_exact": str(x_ex),
                             "viol": bool(viol)})
    return out_rows, n_viol


def probe_minimal(rng, max_support=5, n_sample=4000):
    """Enumerate small-support integer states, exact adversarial check."""
    import scipy.optimize as so
    import numpy as np
    from research.r1320_star_cone import state_at_f, X_of_state_f
    cand = []
    entries = [(k, s) for s in (0, 1) for k in range(15)
               if not (s == 1 and not (PARTS[k][0] == PARTS[k][2]))]
    n = len(entries)
    found = []
    tested = 0
    for _ in range(n_sample):
        k = rng.randint(2, max_support)
        supp = rng.sample(entries, k)
        v = [0] * 30
        for (pi_i, s) in supp:
            v[st2(PARTS[pi_i], s)] = rng.choice([1, 1, 2])
        X0 = X_of_state(v)
        if X0 > 0:
            for (pi_i, s) in supp:
                i0, i1 = st2(PARTS[pi_i], 0), st2(PARTS[pi_i], 1)
                v[i0], v[i1] = v[i1], v[i0]
            for kk in range(15):
                if not (PARTS[kk][0] == PARTS[kk][2]):
                    v[st2(PARTS[kk], 1)] = 0
            X0 = X_of_state(v)
        if X0 > 0:
            continue
        # float adversarial
        vf = [float(t) for t in v]

        def negobj(t):
            return -X_of_state_f(state_at_f(vf, [np.exp(tt) for tt in t]))

        res = so.differential_evolution(
            negobj, [(-6, 6)] * 4, seed=rng.randint(0, 10 ** 6),
            maxiter=60, tol=1e-9)
        tested += 1
        if -res.fun > 0:
            xs = [Fraction(str(round(float(np.exp(t)), 6))) for t in res.x]
            x_ex = X_of_state(state_at(v, xs))
            if x_ex > 0:
                found.append({
                    "support": [[list(PARTS[i >> 1]), i & 1, str(v[i])]
                                for i in range(30) if v[i] != 0],
                    "X": str(X0), "Xp": str(x_ex),
                    "x": [str(t) for t in xs]})
                if len(found) <= 8:
                    print("MINIMAL VIOL:", found[-1], flush=True)
    return found, tested


def main():
    rng = random.Random(13221)
    print("== (a) degree probe ==", flush=True)
    deg_rows = probe_degree(rng)
    # family deg check
    x0, x1, x2, x3 = sp.symbols("x0:4", positive=True)
    v = [Fraction(0)] * 30
    v[st2(canon((0, 1, 2, 3)), 0)] = Fraction(1)
    v[st2(canon((0, 1, 0, 2)), 1)] = Fraction(1)
    fam_degs = []
    w_rng = random.Random(7)
    for h in range(2):
        xs = [sp.Integer(w_rng.randint(1, 4)) for _ in range(4)]
        v = state_at(v, xs)
    P = Xp_sym(v, [x0, x1, x2, x3])
    fam_degs.append(sp.Poly(P, x0, x1, x2, x3).total_degree())
    print("family (2 hubs) deg:", fam_degs, flush=True)

    print("== (b) cross-pair sign probe ==", flush=True)
    cp_rows, n_cp_viol = probe_crosspair(rng)
    print("cross-pair viol:", n_cp_viol, flush=True)

    print("== (c) minimal violating states ==", flush=True)
    found, tested = probe_minimal(rng)
    print("minimal: found", len(found), "of", tested, flush=True)

    data = {"deg_rows": deg_rows, "fam_degs": fam_degs,
            "crosspair": {"nviol": n_cp_viol, "rows": cp_rows},
            "minimal": {"found": found, "tested": tested}}
    p = out("finiten", "r1322b_star_probes.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1, default=str)
    print("saved:", p)


if __name__ == "__main__":
    main()
