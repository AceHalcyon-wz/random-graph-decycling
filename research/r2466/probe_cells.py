#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Exact cell audit for bucket-level tau and candidate exchange identities."""
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2465.tau_engine import tau_A, PHI  # noqa: E402


def run(name, nv, edges, terms):
    N, tau, splits = tau_A(nv, edges, terms)
    print(name, "terms", terms, "tau", tau, "|S|", len(splits))
    print("rows F, cols G; order n,a,b,c,e")
    for p in ("n", "a", "b", "c", "e"):
        print(p, [N[(p, q)] for q in ("n", "a", "b", "c", "e")])
    pos = (N[("b", "a")] + N[("b", "c")] + N[("c", "n")]
           + N[("c", "a")] + N[("c", "c")])
    neg = N[("n", "e")]
    print("tau/2", tau // 2, "five_pos", pos, "N_ne", neg,
          "identity residual", tau // 2 - (pos - neg),
          "N_nb", N[("n", "b")], "N_bn", N[("b", "n")])


def main():
    run("K3", 3, [(0, 1), (1, 2), (0, 2)], (0, 1, 2))
    run("K4", 4, [(i, j) for i in range(4) for j in range(i + 1, 4)], (0, 1, 2))
    run("theta222", 5,
        [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)], (2, 3, 4))
    petersen = []
    for i in range(5):
        petersen.append((i, (i + 1) % 5))
        petersen.append((5 + i, 5 + (i + 2) % 5))
        petersen.append((i, 5 + i))
    run("Petersen", 10, petersen, (0, 1, 2))


if __name__ == "__main__":
    main()
