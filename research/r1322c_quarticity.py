# -*- coding: utf-8 -*-
"""R1322c: which monomial coefficients of X'(x) vanish on realizable states?

For 4-spoke star map: X'(x) = Q(A(x) v).
Naive degree bound 8; structural (all-state) vanishing: |a| in {7,8} (hand-checked).
This probe: numerically extract coefficients c_a(v) for |a| = 4..8, for
  - realizable states (random networks, exact Fraction),
  - generic states (small integers),
and detect which c_a vanish identically on realizable samples but not generic.
"""
import itertools
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, st2  # noqa: E402
from research.r1320_star_cone import (  # noqa: E402
    X_of_state, state_at, state_of,
)


def coeffs_via_derivs(v, degmax=8):
    """Exact coefficients c_a of X'(x) via symmetric finite differences at 0.
    Uses X'(x) = Q(A(x)v); coefficient extraction via repeated differences."""
    # monomials as exponent tuples
    monos = []
    for tot in range(0, degmax + 1):
        for a in itertools.product(range(degmax + 1), repeat=4):
            if sum(a) == tot:
                monos.append(a)
    vals = {}

    def Xp(xs):
        return X_of_state(state_at(v, xs))

    # evaluation-based extraction on a grid: c_a of monomial x^a from values on {0..}? 
    # simpler: use sympy-free symmetric difference with step 1 tensor grid of size (degmax+1)^4
    # too big; instead use the structure: evaluate at x_i in {0,1,2,...,k}? no.
    # Use exact polynomial arithmetic: build coefficients of A(x)v per state
    # via enumerating (pi, eps, S) contributions.
    from research.r1293_k4m_transfer import SUBSETS4, merge_blocks
    # A(x) v as dict per output slot: {mono -> coefficient}
    acc = {}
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
            a = [0, 0, 0, 0]
            for i in S:
                a[i] += 1
            key = st2(pi2, eps)
            acc.setdefault(key, {})
            t = tuple(a)
            acc[key][t] = acc[key].get(t, 0) + val
    # compute Q = A1*B0 - A0*B1 as coefficient dict
    def bucket(slot):
        pi = PARTS[slot >> 1]
        eps = slot & 1
        ab = (pi[1] == pi[3])
        return ('B' if ab else 'A') + str(eps)

    pol = {}
    for slot, d in acc.items():
        b = bucket(slot)
        for t, c in d.items():
            pol.setdefault(b, {})
            pol[b][t] = pol[b].get(t, 0) + c

    def mul(p, q):
        r = {}
        for t1, c1 in p.items():
            for t2, c2 in q.items():
                t = tuple(t1[i] + t2[i] for i in range(4))
                r[t] = r.get(t, 0) + c1 * c2
        return r

    def sub(p, q):
        r = dict(p)
        for t, c in q.items():
            r[t] = r.get(t, 0) - c
        return r

    P1 = mul(pol.get('A1', {}), pol.get('B0', {}))
    P0 = mul(pol.get('A0', {}), pol.get('B1', {}))
    D = sub(P1, P0)
    return D, pol


def rand_net(rng, nve, p):
    nv = 4 + nve
    edges = [(0, 2)]
    for i in range(nv):
        for j in range(i + 1, nv):
            if (i, j) != (0, 2) and rng.random() < p:
                edges.append((i, j))
    wts = [Fraction(rng.randint(1, 3)) for _ in range(len(edges))]
    return nv, edges, wts


def main():
    rng = random.Random(13222)
    # realizable samples
    real_deg = []
    real_zero = {}
    real_nz = {}
    nsamp = 24
    for rep in range(nsamp):
        nv, edges, wts = rand_net(rng, rng.choice([1, 2]), 0.5)
        if len(edges) > 9:
            continue
        v = state_of(nv, edges, 0, wts)
        D, _ = coeffs_via_derivs(v)
        deg = max((sum(t) for t in D if D[t] != 0), default=0)
        real_deg.append(deg)
        for t, c in D.items():
            if sum(t) >= 5:
                key = t
                if c == 0:
                    real_zero[key] = real_zero.get(key, 0) + 1
                else:
                    real_nz[key] = real_nz.get(key, 0) + 1
    print("realizable degs:", real_deg, flush=True)
    hi = sorted(set(list(real_zero.keys()) + list(real_nz.keys())))
    print("realizable |a|>=5 nonzero coeffs:", {k: real_nz[k] for k in sorted(real_nz)}, flush=True)

    # generic samples
    gen_deg = []
    gen_nz = {}
    for rep in range(nsamp):
        v = [0] * 30
        for s in (0, 1):
            for k in range(15):
                if s == 1 and not (PARTS[k][0] == PARTS[k][2]):
                    continue
                v[st2(PARTS[k], s)] = rng.choice([0, 0, 1, 2])
        D, _ = coeffs_via_derivs(v)
        deg = max((sum(t) for t in D if D[t] != 0), default=0)
        gen_deg.append(deg)
        for t, c in D.items():
            if sum(t) >= 5 and c != 0:
                gen_nz[t] = gen_nz.get(t, 0) + 1
        if rep < 6:
            print("  generic deg:", deg, flush=True)
    print("generic degs:", gen_deg, flush=True)
    print("generic |a|>=5 nonzero coeff count:", len(gen_nz), flush=True)

    data = {"real_deg": real_deg,
            "real_nz": {str(k): v for k, v in real_nz.items()},
            "gen_deg": gen_deg,
            "gen_nz": {str(k): v for k, v in gen_nz.items()}}
    p = out("finiten", "r1322c_quarticity.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", p)


if __name__ == "__main__":
    main()
