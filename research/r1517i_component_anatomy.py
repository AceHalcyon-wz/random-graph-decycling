# -*- coding: utf-8 -*-
"""R1517i: anatomy of flip-graph components.

Pick small instances at m=2n-4 and at general m; print for each component:
size, class counts, degree sequence, and (for small components) the list of
colorings as (|A|, type, mask).  Goal: guess the local structure that forces
component-wise cancellation.
"""
import random, importlib.util, collections

spec = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def valid_masks(n, E):
    m = len(E)
    out = []
    for mask in range(1 << m):
        dA = med.DSU(n)
        ok = True
        for i, (u, v) in enumerate(E):
            if mask >> i & 1 and not dA.union(u, v):
                ok = False
                break
        if not ok:
            continue
        dB = med.DSU(n)
        for i, (u, v) in enumerate(E):
            if not (mask >> i & 1) and not dB.union(u, v):
                ok = False
                break
        if ok:
            out.append(mask)
    return out


def components(valid, m):
    vset = set(valid)
    seen = set()
    comps = []
    for s in valid:
        if s in seen:
            continue
        stack = [s]; seen.add(s); comp = []
        while stack:
            x = stack.pop(); comp.append(x)
            for i in range(m):
                y = x ^ (1 << i)
                if y in vset and y not in seen:
                    seen.add(y); stack.append(y)
        comps.append(comp)
    return comps


def type_of(mask, n, E, g=0, a=1, b=2):
    tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
    return tA, cA, tB, cB


def main():
    rng = random.Random(7)
    # instance 1: n=7, m=10 (2n-4)
    n, m = 7, 10
    allE = [(u, v) for u in range(n) for v in range(u + 1, n)]
    for trial in range(3):
        E = rng.sample(allE, m)
        valid = valid_masks(n, E)
        comps = components(valid, m)
        print("=" * 70)
        print("n", n, "m", m, "E", E, "valid", len(valid), "ncomp", len(comps))
        for comp in sorted(comps, key=len)[:6]:
            cnt = collections.Counter()
            degs = {}
            for x in comp:
                tA, cA, tB, cB = type_of(x, n, E)
                cnt[(tA, tB)] += 1
                d = 0
                for i in range(m):
                    y = x ^ (1 << i)
                    if y in set(comp):
                        d += 1
                degs[d] = degs.get(d, 0) + 1
            print("  comp size", len(comp), "classes", dict(cnt), "deg", dict(sorted(degs.items())))
            if len(comp) <= 14:
                for x in sorted(comp, key=lambda z: (bin(z).count("1"), z)):
                    tA, cA, tB, cB = type_of(x, n, E)
                    print("     |A|", bin(x).count("1"), "cA", cA, "type", (tA, tB), "A",
                          [E[i] for i in range(m) if x >> i & 1])


if __name__ == "__main__":
    main()