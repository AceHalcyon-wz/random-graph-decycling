#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Two-sided one-for-one swaps for bucket-level B* -> A\\B matching."""
import itertools
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "research" / "r2464"))
from research.r2464 import r2464_core as C  # noqa: E402
from research.r2464 import r2464_matching_test as MT  # noqa: E402


def swap_candidates(al, ks):
    d = al.info(ks)
    if d is None:
        return []
    F, G = d["F"], d["G"]
    out = {}
    for hi, h in enumerate(G):
        for fi, f in enumerate(F):
            # adjust per-item counts directly
            ks2 = list(ks)
            # find item indices for pairs deterministically
            ih = next(i for i, (p, m) in enumerate(al.items) if p == h)
            iff = next(i for i, (p, m) in enumerate(al.items) if p == f)
            if ks2[iff] <= 0:
                continue
            ks2[ih] += 1
            ks2[iff] -= 1
            if tuple(ks2) == ks:
                continue
            d2 = al.info(tuple(ks2))
            if d2 is None:
                continue
            if C.find(d2["pF"], al.u) == C.find(d2["pF"], al.v):
                continue
            if C.find(d2["pG"], al.v) == C.find(d2["pG"], al.w):
                continue
            if d2["cF"] == "n":
                continue
            out[tuple(ks2)] = (h, f)
    return list(out)


def run_witness():
    items = (((0, 1), 1), ((0, 2), 1), ((0, 3), 1), ((0, 4), 1),
             ((1, 2), 1), ((2, 4), 1))
    al = C.Alpha(5, items, 3, 1, 4)
    S, A, B = al.sets()
    Bstar = [ks for ks in B if S[ks]["vw"]]
    AB = set(A) - set(B)
    adj = {}
    for ks in Bstar:
        cand = swap_candidates(al, ks)
        adj[ks] = [x for x in cand if x in AB]
        print("source", ks, "F", S[ks]["F"], "cands", len(adj[ks]))
    mm, match = MT.max_matching(adj, Bstar)
    print("B*", len(Bstar), "AB", len(AB), "matching", mm)
    return mm == len(Bstar)


def main():
    print("witness saturated", run_witness())
    for n in (3, 4):
        tot = defaultdict(int)
        bad_examples = []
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
                        Bstar = [ks for ks in B if S[ks]["vw"]]
                        AB = set(A) - set(B)
                        adj = {}
                        for ks in Bstar:
                            adj[ks] = [x for x in swap_candidates(al, ks) if x in AB]
                        mm, _ = MT.max_matching(adj, Bstar)
                        tot["buckets"] += 1
                        tot["sources"] += len(Bstar)
                        tot["matched"] += mm
                        if mm < len(Bstar):
                            tot["unsat"] += 1
                            if len(bad_examples) < 2:
                                bad_examples.append((items, (u, v, w), len(Bstar), mm))
        print("n", n, dict(tot), "bad", bad_examples[:1])


if __name__ == "__main__":
    main()
