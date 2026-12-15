#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Component-count shells of bucket tau and negative (n,e) cells."""
import random
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2465.tau_engine import graph_data, _cls_from_comp, PHI  # noqa: E402


def analyze(nv, edges, terms):
    data = graph_data(nv, edges, 'A')
    shells = defaultdict(lambda: defaultdict(int))
    for mask, cf, cg in data:
        cF = len(set(cf)); cG = len(set(cg))
        pF = _cls_from_comp(cf, *terms); pG = _cls_from_comp(cg, *terms)
        key = (cF, cG)
        shells[key][(pF, pG)] += 1
    out = {}
    for key, cells in shells.items():
        tau = sum(PHI[pq] * n for pq, n in cells.items())
        out[key] = (tau, dict(cells))
    return out


def main():
    cases = []
    # K4-e and known Petersen terminal triple
    cases.append(("K4-e", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)], (0, 1, 2)))
    cases.append(("theta222", 5, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)], (2, 3, 4)))
    rng = random.Random(246621)
    for it in range(8):
        n = 7
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        E = rng.sample(pairs, rng.randint(7, 10))
        cases.append((f"rand{it}", n, E, (0, 1, 2)))
    for name, n, E, terms in cases:
        out = analyze(n, E, terms)
        print(name)
        for key, (tau, cells) in sorted(out.items()):
            neg = cells.get(("n", "e"), 0) + cells.get(("e", "n"), 0)
            pos = sum(v for pq, v in cells.items() if PHI[pq] > 0)
            print("  cF,cG", key, "tau", tau, "pos", pos, "neg_ne", neg)


if __name__ == "__main__":
    main()
