# -*- coding: utf-8 -*-
"""
R1359 -- case 2 of B_11: e = (a, x) touches marker a (x ordinary, x not b).

Goals (exact integer polynomials; engine = Dg_poly + classes_star):
  (1) verify the four class identities of case 2:
        a1 = [d1d2][r=1]A1(N+e)  ==  Sigma^{f forest, g,a,x pairwise sep}
        a2 = [d1d2][r=1]A2(N+e)  ==  Sigma^{f forest, a!~x, g!~b}
        z1 = [d1d2][r=1]Z(N+e)   ==  Sigma^{f forest, a!~x}
        s1 = [d1d2][r=1]S(N+e)   ==  Sigma^{f forest, g,a,b,x all sep}
     (all on N + star, star exponent (1,1))
  (2) verify the B_11 assembly:
        B11 := [w_e^1 d1 d2] D_g(N+e)
             == [d1d2](a1*A2) + [d1d2](A1*a2) - [d1d2](z1*S) - [d1d2](Z*s1)
     with full d-shard convolutions.
  (3) report negativity counts of the four summands.

Usage: python research/r1359_case2.py [trials] [seed]
"""
import sys
import itertools
import random

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341b_level3_lowerbound import forests, comps, monom
from r1341l_second_coeff import Dg_poly
from r1354c_b_verify import classes_star, strip, mul, add


def shard(P, r_val):
    """(r= r_val) slice -> dict[(i,j)] = {H-edge exp tuple: coeff}"""
    out = {}
    for (r, rest), c in P.items():
        if r != r_val:
            continue
        i, j = rest[-2], rest[-1]
        ekey = rest[:-2]
        out.setdefault((i, j), {})
        out[(i, j)][ekey] = out[(i, j)].get(ekey, 0) + c
    return {k: {e: c2 for e, c2 in v.items() if c2 != 0}
            for k, v in out.items()}


def muld(P, Q):
    """multiply two d-sharded polys: result d-sharded"""
    R = {}
    for (i1, j1), p in P.items():
        for (i2, j2), q in Q.items():
            ij = (i1 + i2, j1 + j2)
            for k1, c1 in p.items():
                for k2, c2 in q.items():
                    kk = tuple(x + y for x, y in zip(k1, k2))
                    R.setdefault(ij, {})
                    R[ij][kk] = R[ij].get(kk, 0) + c1 * c2
    return {ij: {k: v for k, v in d.items() if v != 0}
            for ij, d in R.items()}


def getd(R, ij):
    return R.get(ij, {})


def sharded_sum(*args):
    """sum of d-sharded dicts with signs: (R, s): sharded_sum((R1,+1),(R2,-1))"""
    out = {}
    for R, s in args:
        for ij, d in R.items():
            out.setdefault(ij, {})
            for k, c in d.items():
                out[ij][k] = out[ij].get(k, 0) + s * c
    return {ij: {k: v for k, v in d.items() if v != 0}
            for ij, d in out.items()}


def take_dd(R):
    return getd(R, (1, 1))


def sigma_forest(n, H, star, cond):
    """sum of forest weights on N+star (star exp shards (i,j)), restricted by
    cond(find) True; returns dict[(i,j)] = {H-exp: coeff}."""
    edges = H + star
    m = len(edges)
    out = {}
    for mask in forests(n, edges):
        find = comps(n, edges, mask)
        if not cond(find):
            continue
        exps = monom(m, mask)
        ij = (exps[-2], exps[-1])
        ekey = exps[:-2]
        out.setdefault(ij, {})
        out[ij][ekey] = out[ij].get(ekey, 0) + 1
    return {k: {e: c for e, c in v.items() if c != 0}
            for k, v in out.items()}


def main(trials=40, seed=1359):
    rnd = random.Random(seed)
    n = 7
    g = 6
    a, b, y1, y2 = 0, 1, 2, 3
    ok1 = [0, 0, 0, 0]
    f1 = [0, 0, 0, 0]
    ok_b11 = fb11 = 0
    negstats = {"T1": 0, "T1p": 0, "T2": 0, "T2p": 0}
    for trial in range(trials):
        x = rnd.choice([4, 5])
        e = (a, x)
        universe = [p for p in itertools.combinations(range(n), 2)
                    if g not in p and p != e]
        H = sorted(rnd.sample(universe, rnd.randint(2, 5)))
        star = [(g, y1), (g, y2)]
        A1f, A2f, Zf, Sf = classes_star(n, H + [e], star, g, a, b,
                                        eidx=len(H))
        a1 = take_dd(shard(A1f, 1))
        a2 = take_dd(shard(A2f, 1))
        z1 = take_dd(shard(Zf, 1))
        s1 = take_dd(shard(Sf, 1))
        # class identity targets
        sg = sigma_forest(n, H, star, lambda f: (f(g) != f(a)) and
                          (f(g) != f(x)) and (f(a) != f(x)))
        sg = take_dd(sg)
        s_ax = sigma_forest(n, H, star, lambda f: f(a) != f(x))
        s_ax_gb = sigma_forest(
            n, H, star,
            lambda f: (f(a) != f(x)) and
            not ((f(g) == f(b)) or
                 (f(g) == f(a) and f(x) == f(b)) or
                 (f(g) == f(x) and f(a) == f(b))))
        s_all = sigma_forest(n, H, star, lambda f: all(
            f(p) != f(q) for p, q in itertools.combinations([g, a, b, x], 2)))
        for i, (lhs, rhs) in enumerate([(a1, sg), (a2, take_dd(s_ax_gb)),
                                        (z1, take_dd(s_ax)),
                                        (s1, take_dd(s_all))]):
            if lhs == rhs:
                ok1[i] += 1
            else:
                f1[i] += 1
                if f1[i] <= 2:
                    print(f"CLASSID-{i}-FAIL:", H, x, len(lhs), len(rhs))
        # engine B11
        Dp, mH = Dg_poly(n, H + [e], g, a, b, [y1, y2])
        Beng = {}
        for exps, c in Dp.items():
            if exps[len(H)] == 1 and exps[mH] == 1 and exps[mH + 1] == 1:
                key = exps[:len(H)]
                Beng[key] = Beng.get(key, 0) + c
        Beng = {k: v for k, v in Beng.items() if v != 0}
        # sharded classes on N (star exponent shards), full d-shards:
        A1n, A2n, Zn, Sn = classes_star(n, H, star, g, a, b)
        A1s = shard(A1n, 0)
        A2s = shard(A2n, 0)
        Zs = shard(Zn, 0)
        Ss = shard(Sn, 0)
        a1s = shard(A1f, 1)
        a2s = shard(A2f, 1)
        z1s = shard(Zf, 1)
        s1s = shard(Sf, 1)
        T1 = take_dd(muld(a1s, A2s))
        T1p = take_dd(muld(A1s, a2s))
        T2 = take_dd(muld(z1s, Ss))
        T2p = take_dd(muld(Zs, s1s))
        # per-shard difference analysis of D1 = T1 - T2 and D2 = T1p - T2p
        m1 = muld(a1s, A2s)
        m2 = muld(z1s, Ss)
        for ij in set(m1) | set(m2):
            dd = dict(getd(m1, ij))
            for k, c in getd(m2, ij).items():
                dd[k] = dd.get(k, 0) - c
            dd = {k: v for k, v in dd.items() if v != 0}
            if any(v < 0 for v in dd.values()):
                negstats["D1_shard_" + str(ij)] = \
                    negstats.get("D1_shard_" + str(ij), 0) + 1
            else:
                negstats["D1_shardOK_" + str(ij)] = \
                    negstats.get("D1_shardOK_" + str(ij), 0) + 1
        m3 = muld(A1s, a2s)
        m4 = muld(Zs, s1s)
        for ij in set(m3) | set(m4):
            dd = dict(getd(m3, ij))
            for k, c in getd(m4, ij).items():
                dd[k] = dd.get(k, 0) - c
            dd = {k: v for k, v in dd.items() if v != 0}
            if any(v < 0 for v in dd.values()):
                negstats["D2_shard_" + str(ij)] = \
                    negstats.get("D2_shard_" + str(ij), 0) + 1
            else:
                negstats["D2_shardOK_" + str(ij)] = \
                    negstats.get("D2_shardOK_" + str(ij), 0) + 1
        pred = {}
        for k, c in T1.items():
            pred[k] = pred.get(k, 0) + c
        for k, c in T1p.items():
            pred[k] = pred.get(k, 0) + c
        for k, c in T2.items():
            pred[k] = pred.get(k, 0) - c
        for k, c in T2p.items():
            pred[k] = pred.get(k, 0) - c
        pred = {k: v for k, v in pred.items() if v != 0}
        if pred == Beng:
            ok_b11 += 1
        else:
            fb11 += 1
            if fb11 <= 3:
                print("B11-ASSEMBLY-FAIL:", H, x, len(pred), len(Beng))
        for nm, P in [("T1", T1), ("T1p", T1p), ("T2", T2), ("T2p", T2p)]:
            if any(v < 0 for v in P.values()):
                negstats[nm] = negstats.get(nm, 0) + 1
        D1 = {}
        for k, c in T1.items():
            D1[k] = D1.get(k, 0) + c
        for k, c in T2.items():
            D1[k] = D1.get(k, 0) - c
        D1 = {k: v for k, v in D1.items() if v != 0}
        D2 = {}
        for k, c in T1p.items():
            D2[k] = D2.get(k, 0) + c
        for k, c in T2p.items():
            D2[k] = D2.get(k, 0) - c
        D2 = {k: v for k, v in D2.items() if v != 0}
        if any(v < 0 for v in D1.values()):
            negstats["D1"] = negstats.get("D1", 0) + 1
        if any(v < 0 for v in D2.values()):
            negstats["D2"] = negstats.get("D2", 0) + 1
        # cross pairings of the four summands
        for nm, (P, Q2) in [("X_a", (T1, T2p)), ("X_b", (T1p, T2)),
                            ("XY_a", (T2, T1p)), ("XY_b", (T2p, T1))]:
            dd = {}
            for k, c in P.items():
                dd[k] = dd.get(k, 0) + c
            for k, c in Q2.items():
                dd[k] = dd.get(k, 0) - c
            dd = {k: v for k, v in dd.items() if v != 0}
            if any(v < 0 for v in dd.values()):
                negstats["pair_" + nm] = negstats.get(
                    "pair_" + nm, 0) + 1
            else:
                negstats["pairOK_" + nm] = negstats.get(
                    "pairOK_" + nm, 0) + 1
    print("== R1359 case-2 summary ==")
    print("class identities ok/fail:",
          list(zip(ok1, f1)))
    print("B11 assembly: ok", ok_b11, "fail", fb11)
    print("neg-containing summands count:", negstats)


if __name__ == "__main__":
    tr = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else 1359
    main(tr, sd)
