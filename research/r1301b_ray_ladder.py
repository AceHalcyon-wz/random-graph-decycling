# -*- coding: utf-8 -*-
"""R1301b: coefficient ladder of the star ray expansion (R1297-A' stress).

For a two-terminal network N (distinguished edge e, terminals a,b), a target
set T and a direction x0 (per-vertex star weights), expand

    X'(t) = X(N + z-star_T(t*x0), e)  =  sum_m C_m t^m ,     C_0 = X(N).

R1297-A' (four-point all-taken case T = {u,v,a,b}):  C_m <= 0 for all m.
If true for all directions, X'(t) < 0 for all t>0 whenever X(N)<0.

This script computes ALL coefficients exactly (integer arithmetic) and counts
positive coefficients per (base, T, direction); it also re-verifies the
PROVED pure-pair cases (|T| in {1}, T in {{u,v},{a,b}}: closed form
C_0=X, C_1=2(sum x)X, C_2=(sum x)^2 X) and records the mixed-subset boundary.

Gates:
  G1  pure-pair closed form match (T={u,v}, {a,b}) -- analytic, coefficientwise.
  G2  coefficient-level scan over bases/directions for T={u,v,a,b} (R1297-A').
  G3  mixed-subset T scan (boundary record).

Landed: finiten/r1301b_ray_ladder.json
"""
import itertools
import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402


def ray_coeffs(nv, edges, e_idx, ta, tb, T, x0):
    """edges: list (u,v,w). T: tuple of vertices. x0: tuple of weights over T.

    Returns dict m -> [a1,b0,a0,b1] coefficient of the four buckets, plus C_m.
    """
    ne = len(edges)
    kT = len(T)
    buck = {}
    for mask in range(1 << ne):
        par = list(range(nv))

        def find(x):
            while par[x] != x:
                x = par[x]
            return x

        ok = True
        w = 1
        for i in range(ne):
            if mask >> i & 1:
                pu, pv, ww = edges[i]
                ru, rv = find(pu), find(pv)
                if ru == rv:
                    ok = False
                    break
                par[ru] = rv
                w *= ww
        if not ok:
            continue
        eps = (mask >> e_idx) & 1
        conn = (find(ta) == find(tb))
        comp_t = [find(t) for t in T]
        Aflag = [find(t) == find(ta) for t in T]
        Bflag = [find(t) == find(tb) for t in T]
        for Smask in range(1 << kT):
            S = [i for i in range(kT) if Smask >> i & 1]
            if len(set(comp_t[i] for i in S)) != len(S):
                continue
            ws = 1
            for i in S:
                ws *= x0[i]
            conn2 = conn
            if not conn2 and len(S) >= 2:
                ai = [i for i in S if Aflag[i]]
                bi = [i for i in S if Bflag[i]]
                if ai and bi and not (len(ai) == 1 and len(bi) == 1 and ai[0] == bi[0]):
                    conn2 = True
            m = len(S)
            slot = buck.setdefault(m, {"A1": 0, "B0": 0, "A0": 0, "B1": 0})
            if eps == 1:
                if conn2: slot["B1"] += w * ws
                else: slot["A1"] += w * ws
            else:
                if conn2: slot["B0"] += w * ws
                else: slot["A0"] += w * ws
    mmax = max(buck) if buck else 0
    C = {}
    for m in range(0, 2 * mmax + 1):
        val = 0
        for i in range(0, m + 1):
            j = m - i
            si = buck.get(i, {"A1": 0, "B0": 0, "A0": 0, "B1": 0})
            sj = buck.get(j, {"A1": 0, "B0": 0, "A0": 0, "B1": 0})
            val += si["A1"] * sj["B0"] - si["A0"] * sj["B1"]
        C[m] = val
    return C, buck


def check_closed_form(nv, edges, e_idx, ta, tb, T, x0):
    """pure-pair: X'(t) = (1 + t*s)^2 X(N), s = sum x0. Compare coefficientwise."""
    C, _ = ray_coeffs(nv, edges, e_idx, ta, tb, T, x0)
    X0, _ = ray_coeffs(nv, edges, e_idx, ta, tb, (), ())
    XN = X0[0]
    s = sum(x0)
    pred = {0: XN, 1: 2 * s * XN, 2: s * s * XN}
    good = all(C.get(m, 0) == pred.get(m, 0) for m in range(0, 3)) and \
        all(C.get(m, 0) == 0 for m in range(3, len(C)))
    return good, XN, C


def scan_positive(C):
    return [m for m in sorted(C) if C[m] > 0]


def main():
    rng = random.Random(13013)
    rows = []
    # ---- bases -------------------------------------------------------------
    bases = []
    # K_{4,2}+e0 and K_{4,3}+e0 with random weights
    for wmode in range(3):
        for m in (2, 3):
            EN = [(0, 2)]
            for h in range(m):
                for i in range(4):
                    EN.append((i, 4 + h))
            wts = [rng.choice([1, 2, 3, 4, 6]) for _ in EN]
            if wmode == 0:
                wts = [1] * len(EN)
            elif wmode == 1:
                wts = [rng.choice([1, 2, 5, 9]) for _ in EN]
            bases.append(("K42e0" if m == 2 else "K43e0", 4 + m, EN, wts, 0, 1, 3))
    # random sparse bases n=6,7
    for rep in range(6):
        nv = 6 if rep < 3 else 7
        EN = [(0, 2)]
        es = {(0, 2)}
        target = rng.randint(7, 10)
        guard = 0
        while len(EN) < target and guard < 200:
            guard += 1
            u = rng.randrange(nv); v = rng.randrange(nv)
            if u == v: continue
            key = (min(u, v), max(u, v))
            if key in es: continue
            es.add(key); EN.append((u, v))
        wts = [rng.choice([1, 2, 3, 5]) for _ in EN]
        bases.append(("rnd%d_%d" % (nv, rep), nv, EN, wts, 0, 1, 3))

    # ---- G1: pure-pair closed form ------------------------------------------
    g1 = {"n": 0, "bad": 0}
    for (name, nv, EN, wts, ei, ta, tb) in bases[:8]:
        E = [(u, v, w) for (u, v), w in zip(EN, wts)]
        for T in [(0, 2), (1, 3)]:
            x0 = tuple(rng.choice([1, 2, 3]) for _ in T)
            good, XN, C = check_closed_form(nv, E, ei, ta, tb, T, x0)
            g1["n"] += 1
            if not good:
                g1["bad"] += 1
                print("G1 BAD", name, T, x0, C, flush=True)
    print("G1 pure-pair closed form: %d checks, %d bad" % (g1["n"], g1["bad"]), flush=True)

    # ---- G2: four-point ladder (R1297-A') -----------------------------------
    g2 = {"n": 0, "pos_coef_cases": 0, "rows": []}
    for (name, nv, EN, wts, ei, ta, tb) in bases:
        E = [(u, v, w) for (u, v), w in zip(EN, wts)]
        T = (0, 1, 2, 3)
        for rep in range(4 if len(EN) <= 13 else 2):
            x0 = tuple(rng.choice([1, 2, 3, 5] if rep < 2 else [1, 1000]) for _ in T)
            C, _ = ray_coeffs(nv, E, ei, ta, tb, T, x0)
            pos = scan_positive(C)
            g2["n"] += 1
            if pos:
                g2["pos_coef_cases"] += 1
                print("G2 POS COEFF", name, x0, {m: C[m] for m in pos}, flush=True)
            if len(g2["rows"]) < 200:
                g2["rows"].append({"base": name, "x0": list(x0),
                                   "C0": C.get(0, 0), "pos": pos,
                                   "deg": max(m for m in C if C[m] != 0) if C else 0})
    print("G2 ladder: %d cases, %d with some positive coefficient"
          % (g2["n"], g2["pos_coef_cases"]), flush=True)

    # ---- G3: mixed-subset boundary record -----------------------------------
    g3 = {"n": 0, "pos_coef_cases": 0}
    for (name, nv, EN, wts, ei, ta, tb) in bases[:6]:
        E = [(u, v, w) for (u, v), w in zip(EN, wts)]
        for T in [(0, 1), (0, 2, 1), (0, 1, 2, 3)]:
            if len(T) > 4: continue
            x0 = tuple(rng.choice([1, 2, 3]) for _ in T)
            C, _ = ray_coeffs(nv, E, ei, ta, tb, T, x0)
            pos = scan_positive(C)
            g3["n"] += 1
            if pos:
                g3["pos_coef_cases"] += 1
    print("G3 mixed-subset: %d cases, %d with some positive coefficient"
          % (g3["n"], g3["pos_coef_cases"]), flush=True)

    data = {"G1": g1, "G2": g2, "G3": g3}
    fn = out("finiten", "r1301b_ray_ladder.json")
    with open(fn, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print("saved:", fn, flush=True)


if __name__ == "__main__":
    main()
