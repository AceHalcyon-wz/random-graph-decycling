#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Full B -> A injection using one-for-one swaps, without fixing A cap B sources."""
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "research" / "r2464"))
from research.r2464 import r2464_core as C  # noqa: E402
from research.r2464 import r2464_matching_test as MT  # noqa: E402


def is_A(al, d):
    # A={n,b,c}: u!~v and F in n/b/c; u!~v alone also admits a.
    return (C.find(d["pF"], al.u) != C.find(d["pF"], al.v)
            and d["cF"] in ("n", "b", "c")
            and C.find(d["pG"], al.v) != C.find(d["pG"], al.w))


def moves(al, ks):
    d = al.info(ks)
    out = set()
    # identity target
    if is_A(al, d):
        out.add(ks)
    for h in d["G"]:
        for f in d["F"]:
            ks2 = list(ks)
            ih = next(i for i, (p, m) in enumerate(al.items) if p == h)
            iff = next(i for i, (p, m) in enumerate(al.items) if p == f)
            if ks2[iff] <= 0:
                continue
            ks2[ih] += 1
            ks2[iff] -= 1
            ks2 = tuple(ks2)
            d2 = al.info(ks2)
            if d2 is not None and is_A(al, d2):
                out.add(ks2)
    return out


def main():
    items = (((0, 1), 1), ((0, 2), 1), ((0, 3), 1), ((0, 4), 1),
             ((1, 2), 1), ((2, 4), 1))
    al = C.Alpha(5, items, 3, 1, 4)
    S, A, B = al.sets()
    adj = {ks: sorted(moves(al, ks)) for ks in B}
    for ks in B:
        print("B", ks, S[ks]["cG"], "degree", len(adj[ks]))
    mm, match = MT.max_matching(adj, list(B))
    print("witness B", len(B), "A", len(A), "matching", mm)
    for ks, img in match.items():
        print(" ", ks, "->", img)
    for n in (3, 4):
        tot = defaultdict(int)
        examples = []
        for items in C.multigraphs(n, 2 * n - 2, 2):
            for u in range(n):
                for v in range(n):
                    for w in range(n):
                        if len({u, v, w}) != 3 or u >= w:
                            continue
                        al = C.Alpha(n, items, u, v, w)
                        if al.cl != "e":
                            continue
                        S, A, B = al.sets()
                        As = {ks for ks in S if is_A(al, S[ks])}
                        adj = {ks: moves(al, ks) for ks in B}
                        mm, _ = MT.max_matching(adj, list(B))
                        tot["buckets"] += 1
                        tot["B"] += len(B)
                        tot["matched"] += mm
                        if mm < len(B):
                            tot["unsat"] += 1
                            if len(examples) < 2:
                                examples.append((items, (u, v, w), len(B), mm))
        print("n", n, dict(tot), "examples", examples[:1])


if __name__ == "__main__":
    main()
