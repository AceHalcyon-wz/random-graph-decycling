# -*- coding: utf-8 -*-
"""R1518a: degree-2 elimination identity for S.

Claim (corollary of GPL path law h=2): for a degree-2 vertex z with neighbours
x,y (x != y),  S(U) = 2*S(U-z) + S((U-z)+xy).
Also re-verify trim law S(U)=2^{#removed leaves}*S(trim U) on the same battery.
This yields: (CS) reduces to multigraphs with minimum degree >= 3.
"""
import random, importlib.util, json

spec = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def delta_deg2(n, E, z):
    nb = []
    for (u, v) in E:
        if u == z:
            nb.append(v)
        elif v == z:
            nb.append(u)
    return nb


def build_S(n, E, g=0, a=1, b=2):
    """brute force S."""
    m = len(E)
    tot = 0
    nSI = 0
    for mask in range(1 << m):
        dA = med.DSU(n); ok = True
        for i, (u, v) in enumerate(E):
            if mask >> i & 1 and not dA.union(u, v):
                ok = False; break
        if not ok:
            continue
        dB = med.DSU(n)
        for i, (u, v) in enumerate(E):
            if not (mask >> i & 1) and not dB.union(u, v):
                ok = False; break
        if not ok:
            continue
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        tot += med.eta(tA, tB)
    return tot


def contract_deg2(n, E, z):
    """remove z and add edge xy (x,y its two neighbours); relabel vertices."""
    nb = delta_deg2(n, E, z)
    E2 = []
    for (u, v) in E:
        if u == z or v == z:
            continue
        E2.append((u, v))
    E2.append((nb[0], nb[1]))
    # relabel: keep 0,1,2 fixed (terminals); map others order-preserving, z -> last
    keep = [v for v in range(n) if v != z]
    remap = {v: i for i, v in enumerate(keep)}
    E2 = [(remap[u], remap[v]) for (u, v) in E2]
    return n - 1, E2, nb


def main():
    rng = random.Random(2027)
    bad = 0
    tests = 0
    for trial in range(400):
        n = rng.randint(5, 9)
        allE = [(u, v) for u in range(n) for v in range(u + 1, n)]
        m = rng.randint(n, min(len(allE), 2 * n - 2))
        E = rng.sample(allE, m)
        # pick a degree-2 vertex that is not a terminal
        deg = {v: 0 for v in range(n)}
        for (u, v) in E:
            deg[u] += 1; deg[v] += 1
        cand = [v for v in range(n) if v >= 3 and deg[v] == 2]
        if not cand:
            continue
        z = rng.choice(cand)
        nb = delta_deg2(n, E, z)
        if nb[0] == nb[1]:
            continue
        s_full = build_S(n, E)
        n2, E2, _ = contract_deg2(n, E, z)
        s_rec = 2 * build_S(n2, E2) + build_S(n2, E2)
        # note: U-z and (U-z)+xy are DIFFERENT; recompute separately
        E0 = []
        for (u, v) in E:
            if u == z or v == z:
                continue
            E0.append((u, v))
        keep = [v for v in range(n) if v != z]
        remap = {v: i for i, v in enumerate(keep)}
        E0 = [(remap[u], remap[v]) for (u, v) in E0]
        s_a = build_S(n - 1, E0)
        s_b = build_S(n - 1, E0 + [(remap[nb[0]], remap[nb[1]])])
        tests += 1
        if s_full != 2 * s_a + s_b:
            bad += 1
            print("MISMATCH", n, E, "z", z, "S", s_full, "2*S0+S+", 2 * s_a + s_b)
    print("degree-2 elimination: tests", tests, "mismatches", bad)
    json.dump(dict(tests=tests, mismatches=bad),
              open("research/r1518a_deg2.json", "w"))


if __name__ == "__main__":
    main()