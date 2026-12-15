#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Search for a single positive cell equal to tau/2 or simple nonnegative formula."""
import sys
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2465.tau_engine import tau_A  # noqa: E402

CLS = ("n", "a", "b", "c", "e")


def all_cycles(maxlen=10):
    for L in range(3, maxlen + 1):
        edges = [(i, (i + 1) % L) for i in range(L)]
        for u in range(L):
            for v in range(u + 1, L):
                for w in range(v + 1, L):
                    yield f"C{L}_{u}{v}{w}", L, edges, (u, v, w)


def main():
    candidates = [(p, q) for p in CLS for q in CLS]
    equal = {pq: 0 for pq in candidates}
    total = 0
    nonzero = 0
    examples = []
    for name, nv, edges, terms in all_cycles(9):
        N, tau, _ = tau_A(nv, edges, terms)
        total += 1
        if tau:
            nonzero += 1
        for pq in candidates:
            if N[pq] == tau // 2:
                equal[pq] += 1
        if tau and len(examples) < 12:
            examples.append((name, tau, {pq: N[pq] for pq in candidates if N[pq]}))
    print("cycles", total, "nonzero", nonzero)
    print("equal counts", equal)
    for x in examples[:5]:
        print(x)

    rng = random.Random(2466)
    bad = {pq: 0 for pq in candidates}
    tot = 0
    for trial in range(120):
        nv = rng.randint(4, 7)
        m = rng.randint(nv, min(nv + 3, nv * (nv - 1) // 2))
        all_e = [(i, j) for i in range(nv) for j in range(i + 1, nv)]
        edges = rng.sample(all_e, m)
        terms = tuple(rng.sample(range(nv), 3))
        N, tau, _ = tau_A(nv, edges, terms)
        if tau < 0:
            print("NEGATIVE", nv, edges, terms, tau)
            return
        tot += 1
        for pq in candidates:
            if N[pq] == tau // 2:
                equal[pq] += 1
            elif N[pq] < tau // 2 and pq in (("c", "c"), ("b", "c"), ("c", "a")):
                bad[pq] += 1
    print("random", tot, "cumulative equal", equal)
    print("cell below tau/2", bad)


if __name__ == "__main__":
    main()
