# -*- coding: utf-8 -*-
"""
R1348-A -- coefficientwise sign of D_g BEYOND the enumerated range.

Known: n<=5 full enumeration (1866 cfg, 9 keys) and n=6 (140616 cfg, all
9 keys incl. C11) give coefficientwise >= 0 for D_g in the H-edge
weights x star weights (adjacent-pair / common-vertex case).

Known counterexample geometry: multi-variable coefficientwise failure
only in the DISJOINT orbit (K4 opposite-edge, -2).  Question here:
does the adjacent (common-vertex) D_g stay coefficientwise >= 0 at
n = 7..9  and on dense structures (K5, K6, K33, Petersen, wheels)?

This script enumerates / samples configurations and checks EVERY
coefficient of the full multivariable polynomial D_g (all d_y split
keys simultaneously).

Usage: python research/r1348a_adjacent_coeff.py rand 7 8 40
       python research/r1348a_adjacent_coeff.py struct
"""
import sys
import itertools
import random
from fractions import Fraction

sys.path.insert(0, ".")
sys.path.insert(0, "..")
from r1341l_second_coeff import Dg_poly


def check_poly(n, H, g, a, b, ylist):
    Dg, mH = Dg_poly(n, H, g, a, b, ylist)
    negs = [(e, c) for e, c in Dg.items() if c < 0]
    return (len(Dg), min(Dg.values()) if Dg else 0,
            negs[:4], mH)


def report(tag, n, H, g, a, b, ylist, agg):
    try:
        nterms, mn, negs, mH = check_poly(n, H, g, a, b, ylist)
    except Exception as exc:                        # noqa: BLE001
        agg["exc"] += 1
        if agg["exc"] <= 5:
            print("EXC", tag, n, H, (g, a, b), ylist, repr(exc))
        return
    agg["cfg"] += 1
    if negs:
        agg["bad"] += 1
        if agg["bad"] <= 10:
            print("NEG", tag, f"n={n}", "H=", H, f"g={g} ab=({a},{b})",
                  f"y={ylist}", "min=", mn, "negs=", negs)
    else:
        if mn < agg.get("minmin", 1):
            agg["minmin"] = mn


def mode_rand(nlo, nhi, trials, seed=1348):
    rnd = random.Random(seed)
    agg = {"cfg": 0, "bad": 0, "exc": 0, "minmin": 1}
    for n in range(nlo, nhi + 1):
        allp = list(itertools.combinations(range(n), 2))
        for t in range(trials):
            g = rnd.randrange(n)
            rest = [v for v in range(n) if v != g]
            a, b = rnd.sample(rest, 2)
            free = [(u, v) for (u, v) in allp if g not in (u, v)]
            # density: keep m moderate so 2^m enumeration is fine
            mmax = min(len(free), 13)
            m = rnd.randint(max(1, mmax - 5), mmax)
            H = sorted(rnd.sample(free, m))
            k = rnd.choice([0, 1, 2])
            pool = [v for v in rest if v not in (a, b)]
            yl = rnd.sample(pool, min(k, len(pool)))
            report("rand", n, H, g, a, b, yl, agg)
        print(f"[rand] n={n} done: cfg={agg['cfg']} bad={agg['bad']}",
              flush=True)
    print("== rand summary ==", agg, flush=True)
    return agg


def mode_struct(only=None):
    agg = {"cfg": 0, "bad": 0, "exc": 0, "minmin": 1}
    # Named graphs with vertex lists; try all (g, a, b) and y-subsets with
    # limited enumeration sizes.
    def K(nv):
        return [(u, v) for u in range(nv) for v in range(u + 1, nv)]

    def wheel(nv):  # hub 0, rim 1..nv-1
        E = [(0, i) for i in range(1, nv)]
        E += [(i, i + 1) for i in range(1, nv - 1)] + [(nv - 1, 1)]
        return E

    def petersen():
        E = [(i, (i + 1) % 5) for i in range(5)]
        E += [(i, i + 5) for i in range(5)]
        E += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
        return E

    def k33():
        return [(u, 3 + v) for u in range(3) for v in range(3)]

    fams = [("K5", 5, K(5)), ("K6", 6, K(6)), ("K33", 6, k33()),
            ("W4", 5, wheel(5)), ("W5", 6, wheel(6)),
            ("Petersen", 10, petersen()),
            ("K7", 7, K(7)), ("Q3", 8, [(u, v) for u in range(8)
                                        for v in range(u + 1, 8)
                                        if bin(u ^ v).count("1") == 1])]
    for name, n, H in fams:
        if only and name not in only:
            continue
        Hs = sorted(set((min(u, v), max(u, v)) for (u, v) in H))
        if len(Hs) > 16:
            print(f"[struct] {name}: m={len(Hs)} > 16, skipped "
                  f"(2^m too large)", flush=True)
            continue
        for g in range(n):
            rest = [v for v in range(n) if v != g]
            for a, b in itertools.combinations(rest, 2):
                pool = [v for v in rest if v not in (a, b)]
                for k in (0, 1, 2):
                    for yl in itertools.combinations(pool, k):
                        report(name, n, Hs, g, a, b, list(yl), agg)
        print(f"[struct] {name} done: cfg={agg['cfg']} bad={agg['bad']}",
              flush=True)
    print("== struct summary ==", agg, flush=True)
    return agg


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "struct":
        only = set(sys.argv[2].split(",")) if len(sys.argv) > 2 and sys.argv[2] else None
        mode_struct(only)
    elif len(sys.argv) > 1 and sys.argv[1] == "rand":
        lo = int(sys.argv[2]) if len(sys.argv) > 2 else 7
        hi = int(sys.argv[3]) if len(sys.argv) > 3 else lo
        tr = int(sys.argv[4]) if len(sys.argv) > 4 else 40
        mode_rand(lo, hi, tr)
    else:
        lo = int(sys.argv[1]) if len(sys.argv) > 1 else 7
        hi = int(sys.argv[2]) if len(sys.argv) > 2 else lo
        tr = int(sys.argv[3]) if len(sys.argv) > 3 else 40
        mode_rand(lo, hi, tr)
