# -*- coding: utf-8 -*-
"""R1517k: fixed/flexible edge diagnostics per flip-graph component.

For each component: which edges are always in A, never in A (fixed), and which
are flexible.  Also: multiset of A-component sizes, B-component sizes.
Goal: detect product/factorization structure or a component invariant.
"""
import random, importlib.util, collections

spec = importlib.util.spec_from_file_location("med", "research/r1517a_median.py")
med = importlib.util.module_from_spec(spec)
spec.loader.exec_module(med)


def valid_masks(n, E):
    m = len(E); out = []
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


def comp_sizes(n, E, mask, g=0, a=1, b=2):
    dA, ra = med.comp_of(n, E, mask)
    groups = collections.Counter(ra)
    dB, rb = med.comp_of(n, E, ((1 << len(E)) - 1) ^ mask)
    groupsB = collections.Counter(rb)
    sa = tuple(sorted(groups.values()))
    sb = tuple(sorted(groupsB.values()))
    return sa, sb


def main():
    rng = random.Random(31337)
    n = 8
    m = 2 * n - 4
    allE = [(u, v) for u in range(n) for v in range(u + 1, n)]
    shown = 0
    for trial in range(60):
        E = rng.sample(allE, m)
        valid = valid_masks(n, E)
        if not valid:
            continue
        comps = components(valid, m)
        big = [c for c in comps if len(c) >= 8]
        if not big:
            continue
        shown += 1
        print("=" * 70)
        print("E", E, "valid", len(valid), "ncomp", len(comps), "sizes", sorted(len(c) for c in comps)[:12])
        for comp in sorted(big, key=len, reverse=True)[:2]:
            cs = set(comp)
            alwaysA = set(range(m)); neverA = set(range(m))
            sigA = collections.Counter(); sigB = collections.Counter()
            for x in comp:
                for i in range(m):
                    if x >> i & 1:
                        neverA.discard(i)
                    else:
                        alwaysA.discard(i)
                sa, sb = comp_sizes(n, E, x)
                sigA[sa] += 1; sigB[sb] += 1
            flex = [E[i] for i in range(m) if i not in alwaysA and i not in neverA]
            print("  size", len(comp), "fixed_in_A", len(alwaysA), "fixed_in_B", len(neverA),
                  "flex", len(flex))
            print("    flex edges", flex)
            print("    A-size multisets", dict(sigA))
            print("    B-size multisets", dict(sigB))
        if shown >= 4:
            break


if __name__ == "__main__":
    main()