# -*- coding: utf-8 -*-
"""R1720-D: coefficientwise Pluecker inequality on larger graphs (exact, mask-based).

Delta_{ef}(t) = z10 z01 - z00 z11 with
  z00 = sum over forests F with e,f not in F                     of t^|F|,
  z10 = sum over F with e,f not in F and F+e a forest             of t^|F|,
  z01 = symmetric in e,f,
  z11 = sum over F with e,f not in F and F+e+f a forest           of t^|F|.
All four are obtained from one boolean table  forest[mask]  (2^m entries),
so there is no contraction bookkeeping and no loop convention to get wrong.
"""
from __future__ import annotations

import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1720a_plucker import pmul, psub  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   'decycling_results', 'cavity')


def forest_table(n, edges):
    m = len(edges)
    tab = bytearray(1 << m)
    tab[0] = 1
    for mask in range(1, 1 << m):
        # acyclic iff every prefix edge, when added, joins two components
        par = list(range(n))
        ok = True
        mm = mask
        while mm:
            low = mm & (-mm)
            i = low.bit_length() - 1
            mm ^= low
            u, v = edges[i]
            # find
            a = u
            while par[a] != a:
                a = par[a]
            b = v
            while par[b] != b:
                b = par[b]
            if a == b:
                ok = False
                break
            par[a] = b
        tab[mask] = 1 if ok else 0
    return tab


def deltas(n, edges, tab, pairs):
    m = len(edges)
    out = []
    for (e, f) in pairs:
        be, bf = 1 << e, 1 << f
        z00 = [0] * (m + 1)
        z10 = [0] * (m + 1)
        z01 = [0] * (m + 1)
        z11 = [0] * (m + 1)
        free = [i for i in range(m) if i != e and i != f]
        for sub in range(1 << len(free)):
            mask = 0
            k = 0
            for j, i in enumerate(free):
                if sub >> j & 1:
                    mask |= 1 << i
                    k += 1
            if tab[mask]:
                z00[k] += 1
                if tab[mask | be]:
                    z10[k] += 1
                if tab[mask | bf]:
                    z01[k] += 1
                if tab[mask | be | bf]:
                    z11[k] += 1
        d = psub(pmul(z10, z01), pmul(z00, z11))
        out.append(d)
    return out


def cubic(n, rng):
    while True:
        stubs = []
        for v in range(n):
            stubs += [v] * 3
        rng.shuffle(stubs)
        seen, edges, ok = set(), [], True
        for i in range(0, len(stubs), 2):
            u, v = stubs[i], stubs[i + 1]
            if u == v or (min(u, v), max(u, v)) in seen:
                ok = False
                break
            seen.add((min(u, v), max(u, v)))
            edges.append((u, v))
        if ok:
            return edges


def main():
    rng = random.Random(11)
    bad = 0
    tot = 0
    for (tag, n, edges) in [
        ("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)]),
        ("K4+e", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)] + [(0, 1)]),
        ("K33", 6, [(i, 3 + j) for i in range(3) for j in range(3)]),
        ("cubic10", 10, cubic(10, rng)),
        ("cubic12", 12, cubic(12, rng)),
    ]:
        tab = forest_table(n, edges)
        pairs = [(e, f) for e in range(len(edges)) for f in range(e + 1, len(edges))]
        ds = deltas(n, edges, tab, pairs)
        negs = sum(1 for d in ds if any(c < 0 for c in d))
        bad += negs
        tot += len(ds)
        print("%-8s n=%d m=%2d pairs=%3d  neg=%d  first=%s"
              % (tag, n, len(edges), len(pairs), negs, ds[0]), flush=True)
        if negs:
            for (e, f), d in zip(pairs, ds):
                if any(c < 0 for c in d):
                    print("   NEG e=%d f=%d delta=%s" % (e, f, d))
    print("\ntotal pairs %d ; negative %d" % (tot, bad))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, 'r1720d_plucker_large.json'), 'w', encoding='utf-8') as fh:
        json.dump(dict(tested=tot, neg=bad), fh, indent=2)


if __name__ == '__main__':
    main()
