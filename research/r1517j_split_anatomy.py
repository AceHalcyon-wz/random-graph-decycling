# -*- coding: utf-8 -*-
"""R1517j: find and dissect split components.

Search instances with many flip-graph components; dump the small components'
colorings (edge sets) and class content, so we can guess the invariant that
separates components and the local pairing that makes Delta cancel.
"""
import random, importlib.util, collections, json

spec = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def valid_masks(n, E):
    m = len(E)
    out = []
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
        if ok:
            out.append(mask)
    return out


def components(valid, m):
    vset = set(valid); seen = set(); comps = []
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


def main():
    rng = random.Random(424242)
    best = None
    for trial in range(300):
        n = rng.choice([7, 8])
        m = 2 * n - 4
        allE = [(u, v) for u in range(n) for v in range(u + 1, n)]
        E = rng.sample(allE, m)
        valid = valid_masks(n, E)
        comps = components(valid, m)
        if len(comps) >= 4:
            score = len(comps)
            if best is None or score > best[0]:
                best = (score, n, E, valid, comps, m)
    print("best instance: ncomp", best[0], "n", best[1], "E", best[2])
    n, E, valid, comps, m = best[1], best[2], best[3], best[4], best[5]
    for ci, comp in enumerate(sorted(comps, key=len)):
        cnt = collections.Counter()
        for x in comp:
            tA, cA, tB, cB = med.kind(x, n, E, 0, 1, 2)
            cnt[(tA, cA, tB, cB)] += 1
        print("-" * 60)
        print("comp", ci, "size", len(comp), "class(cA,cB)", dict(cnt))
        if len(comp) <= 8:
            for x in comp:
                print("    |A|", bin(x).count("1"), "A=", [E[i] for i in range(m) if x >> i & 1],
                      "B=", [E[i] for i in range(m) if not (x >> i & 1)])
        # invariant guess: set of edges that are 'always in A' / 'never in A'
        alwaysA = set(range(m))
        neverA = set(range(m))
        for x in comp:
            for i in range(m):
                if x >> i & 1:
                    neverA.discard(i)
                else:
                    alwaysA.discard(i)
        print("    alwaysA", [E[i] for i in sorted(alwaysA)], "neverA", [E[i] for i in sorted(neverA)])


if __name__ == "__main__":
    main()