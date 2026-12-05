# -*- coding: utf-8 -*-
"""R1519-G: debug SI single-flip degree discrepancy.

Claims to test:
  (i) at m = 2n-4, an (S,I) coloring has c(A)=3, c(B)=1 (B spanning tree);
  (ii) B spans tree => exactly 2 B-edges cross the A-components, hence fwd degree = 2;
  (iii) A-edge flips are impossible (B is connected).
Print explicit counterexample if any.
"""
import importlib.util
import random
import sys


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


med = load('research/r1517a_median.py', 'med')


def diagnose(n, E, g, a, b):
    m = len(E)
    cols = med.enumerate_colorings(n, E)
    out = []
    for mask in cols:
        tA, cA, tB, cB = med.kind(mask, n, E, g, a, b)
        if tA == 'S' and tB == 'I':
            # crossing edges of B over A components
            dA = med.DSU(n)
            dB = med.DSU(n)
            for i, (u, v) in enumerate(E):
                if mask >> i & 1:
                    dA.union(u, v)
                else:
                    dB.union(u, v)
            cross = sum(1 for i, (u, v) in enumerate(E)
                        if not (mask >> i & 1) and dA.find(u) != dA.find(v))
            nbrs = []
            for i in range(m):
                v2 = mask ^ (1 << i)
                if v2 in cols:
                    t2 = med.kind(v2, n, E, g, a, b)
                    nbrs.append((i, E[i], mask >> i & 1, t2))
            out.append(dict(mask=mask, cA=cA, cB=cB, cross=cross, deg=len(nbrs),
                            nbrs=[(i, e, bit, t2) for (i, e, bit, t2) in nbrs]))
            if len(out) >= 3:
                break
    return out


def main():
    rng = random.Random(424242)
    trials = []
    for trial in range(6):
        n = rng.choice([6, 7, 8])
        m = rng.choice([n, n + 1, 2 * n - 5, 2 * n - 4])
        E = []
        for _ in range(m):
            u = rng.randrange(n)
            v = rng.randrange(n)
            while v == u:
                v = rng.randrange(n)
            E.append((u, v))
        gg, aa, bb = rng.sample(range(n), 3)
        trials.append((n, E, gg, aa, bb))
    for idx in (3, 1):
        n, E, g, a, b = trials[idx]
        print('=== trial', idx, 'n', n, 'm', len(E), 'edges', E, 'g,a,b', g, a, b)
        res = diagnose(n, E, g, a, b)
        for r in res:
            print(' SI mask', r['mask'], 'cA', r['cA'], 'cB', r['cB'], 'cross', r['cross'],
                  'deg', r['deg'])
            for nb in r['nbrs']:
                print('    flip i=%d e=%s bit=%d -> %s' % nb)


if __name__ == '__main__':
    main()