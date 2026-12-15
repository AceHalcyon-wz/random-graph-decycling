#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Exact S-T separator identity on H=G-(B cap B') for optimal pairs."""
import sys
from collections import deque
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2466.hamming_entropy import max_pf_sets  # noqa: E402


def has_st_path(n, edges, Hmask, Smask, Tmask):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        if Hmask >> a & 1 and Hmask >> b & 1:
            adj[a].append(b); adj[b].append(a)
    seen = Smask
    dq = deque(v for v in range(n) if Smask >> v & 1)
    while dq:
        x = dq.popleft()
        for y in adj[x]:
            bit = 1 << y
            if not (seen & bit) and Hmask & bit:
                if Tmask & bit:
                    return True
                seen |= bit
                dq.append(y)
    return False


def main():
    n, edges = 8, [(0, 1), (0, 4), (0, 5), (0, 6), (0, 7),
                   (1, 2), (1, 3), (1, 4), (1, 7),
                   (2, 4), (2, 5), (2, 6), (2, 7),
                   (3, 4), (3, 5), (3, 6), (3, 7),
                   (4, 6), (4, 7), (6, 7)]
    full = (1 << n) - 1
    K, sets = max_pf_sets(n, edges)
    Bs = [full ^ A for A in sets]
    B = sum(1 << v for v in range(4))
    Bp = sum(1 << v for v in range(4, 8))
    assert B in Bs and Bp in Bs
    common = B & Bp
    H = full ^ common
    Smask = B & ~Bp
    Tmask = Bp & ~B
    print("H", H, "S", bin(Smask), "T", bin(Tmask), "ST connected",
          has_st_path(n, edges, H, Smask, Tmask))
    # every Z with |Z|<4 leaves an S-T path (otherwise Z would be a smaller cover)
    import itertools
    for zr in range(4):
        no_path = 0
        for Z in itertools.combinations(range(n), zr):
            Zm = sum(1 << v for v in Z)
            if has_st_path(n, edges, H ^ Zm, Smask & ~Zm, Tmask & ~Zm):
                continue
            no_path += 1
        print("Z size", zr, "separators", no_path)


if __name__ == "__main__":
    main()
