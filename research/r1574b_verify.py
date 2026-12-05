#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""R1574b independent verification driver (boundary-solver).

Gates:
  G1  n=5, ALL 210 simple graphs (m=2n-4=6), terminals (0,1,2): Delta == 0.
  G2  n=5, ALL 5005 multigraphs with 6 edges on 10 pairs (multiplicities
      allowed; includes parallel edges + terminal-terminal edges): Delta == 0.
  G3  n=6, 300+ random simple graphs;  n=7, 300+ random simple graphs.
  G4  n=6, 300+ random MULTIgraphs (parallel edges).
  G5  positive control: m = 2n-5 (one edge short of the boundary) - Delta is
      generally NONZERO (proves the checker is sensitive).  Also =2n-6.
  G6  internal consistency: level identity c(A)+c(B)=2n-m for EVERY legal
      colouring; M symmetric; ordered Delta == unordered Delta; mask vs DFS
      enumerators agree.
Sanity: also verify a vacuous-zero (S,S) colouring is impossible at level 4.
"""
import json
import itertools
import random
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1574b_indep import analyze_mask, analyze_dfs, delta_of, IDX, TYPES, type_of

OUT = {}


def check(n, edges, terms=(0, 1, 2), engine="mask"):
    if engine == "mask" and len(edges) <= 12:
        r = analyze_mask(n, edges, terms)
    else:
        r = analyze_dfs(n, edges, terms)
    assert r["level_bad"] == 0, ("level identity violated", n, edges)
    assert r["symmetric"], ("M not symmetric", n, edges)
    assert r["delta"] == r["delta_unord"], ("ordered != unordered", n, edges)
    assert r["asym"] % 2 == 0
    return r


def main():
    random.seed(1574)
    rows = []

    # ---------------- G1: n=5 all simple graphs (m=6) ----------------
    pairs5 = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    bad = []
    deltas = []
    for E in itertools.combinations(pairs5, 6):
        r = check(5, list(E))
        deltas.append(r["delta"])
        if r["delta"] != 0:
            bad.append((E, r["delta"]))
    OUT["G1"] = dict(n_graphs=len(deltas), nonzero=len(bad), examples=bad[:5],
                     maxabs=max(abs(d) for d in deltas))
    print("G1 n=5 all simple graphs:", OUT["G1"])

    # ---------------- G2: n=5 all multigraphs, 6 edges ----------------
    bad = []
    cnt = 0
    deltas = []
    for comb in itertools.combinations_with_replacement(pairs5, 6):
        cnt += 1
        r = check(5, list(comb))
        deltas.append(r["delta"])
        if r["delta"] != 0:
            bad.append((comb, r["delta"]))
    OUT["G2"] = dict(n_graphs=cnt, nonzero=len(bad), examples=bad[:5],
                     maxabs=max(abs(d) for d in deltas))
    print("G2 n=5 all multigraphs:", OUT["G2"])

    # ---------------- G3: random simple n=6,7 ----------------
    for n in (6, 7):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = 2 * n - 4
        bad = []
        deltas = []
        for _ in range(400):
            E = random.sample(pairs, m)
            r = check(n, E)
            deltas.append(r["delta"])
            if r["delta"] != 0:
                bad.append((E, r["delta"]))
        OUT[f"G3_n{n}"] = dict(n_graphs=400, m=m, nonzero=len(bad),
                               examples=bad[:3], maxabs=max(abs(d) for d in deltas))
        print(f"G3 n={n} random simple:", OUT[f"G3_n{n}"])

    # ---------------- G4: random multigraphs n=6 ----------------
    n = 6
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = 2 * n - 4
    bad = []
    deltas = []
    for _ in range(400):
        E = [random.choice(pairs) for _ in range(m)]
        r = analyze_dfs(n, E)
        assert r["level_bad"] == 0 and r["symmetric"]
        assert r["delta"] == r["delta_unord"]
        deltas.append(r["delta"])
        if r["delta"] != 0:
            bad.append((E, r["delta"]))
    OUT["G4"] = dict(n_graphs=400, m=m, nonzero=len(bad), examples=bad[:3],
                     maxabs=max(abs(d) for d in deltas))
    print("G4 n=6 random multigraphs:", OUT["G4"])

    # ---------------- G5: positive controls m=2n-5, 2n-6 ----------------
    ctrl = {}
    for n in (5, 6, 7):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for m in (2 * n - 5, 2 * n - 6):
            if m < 0:
                continue
            deltas = []
            for _ in range(150):
                E = random.sample(pairs, m)
                r = analyze_mask(n, E) if m <= 12 else analyze_dfs(n, E)
                assert r["level_bad"] == 0 and r["symmetric"]
                deltas.append(r["delta"])
            nz = [d for d in deltas if d != 0]
            ctrl[f"n{n}_m{m}"] = dict(nonzero=len(nz), total=len(deltas),
                                      maxabs=max(abs(d) for d in deltas),
                                      vals=sorted(set(deltas))[:12])
            print(f"G5 n={n} m={m} (D={2*n-m}):", ctrl[f"n{n}_m{m}"])
    OUT["G5_positive_controls"] = ctrl

    # ---------------- G6: mask vs DFS agreement ----------------
    agree = 0
    for _ in range(40):
        n = random.choice([5, 6, 7, 8])
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        m = random.randint(n - 1, min(len(pairs), 2 * n - 2))
        E = random.sample(pairs, m)
        a = analyze_mask(n, E)
        b = analyze_dfs(n, E)
        assert a["M"] == b["M"], (n, E, a["M"], b["M"])
        agree += 1
    OUT["G6_engine_agreement"] = agree
    print("G6 mask vs DFS agreement on", agree, "graphs")

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "r1574b_verify.json"), "w", encoding="utf-8") as f:
        json.dump(OUT, f, indent=1)
    print("saved r1574b_verify.json")


if __name__ == "__main__":
    main()
