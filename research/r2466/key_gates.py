#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""R2466 key gates: entropy reduction, Menger separator instance, and d=4 beta=1 witness."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "decycling_results" / "finiten" / "r2466_delta_packing_witness.json"
EDGES = [(0, 1), (0, 4), (0, 5), (0, 6), (0, 7),
         (1, 2), (1, 3), (1, 4), (1, 7),
         (2, 4), (2, 5), (2, 6), (2, 7),
         (3, 4), (3, 5), (3, 6), (3, 7),
         (4, 6), (4, 7), (6, 7)]
N = 8
S = {0, 1, 2, 3}
T = {4, 5, 6, 7}


def mask_of(vs):
    return sum(1 << v for v in vs)


def components(mask):
    unseen = mask
    out = []
    while unseen:
        seed = unseen & -unseen
        comp = seed
        frontier = seed
        unseen ^= seed
        while frontier:
            b = frontier & -frontier
            frontier ^= b
            v = b.bit_length() - 1
            for a, w in EDGES:
                if a == v:
                    u = w
                elif w == v:
                    u = a
                else:
                    continue
                bit = 1 << u
                if unseen & bit:
                    unseen ^= bit
                    comp |= bit
                    frontier |= bit
        out.append(comp)
    return out


def induced_edges(mask):
    return sum(1 for a, b in EDGES if (mask >> a & 1) and (mask >> b & 1))


def pf_independent(mask):
    for comp in components(mask):
        vs = [v for v in range(N) if comp >> v & 1]
        if induced_edges(comp) > len(vs):
            return False
    return True


def main():
    full = (1 << N) - 1
    assert pf_independent(mask_of(S))
    assert pf_independent(mask_of(T))
    small_bad = 0
    for zr in range(4):
        from itertools import combinations
        for Z in combinations(range(N), zr):
            if pf_independent(full ^ mask_of(Z)):
                small_bad += 1
    assert small_bad == 0
    # every non-pf set contains an inclusion-minimal non-pf witness
    witnesses = []
    for W in range(1, 1 << N):
        if pf_independent(W):
            continue
        if all(pf_independent(W ^ (1 << v)) for v in range(N) if W >> v & 1):
            witnesses.append(W)
    assert len(witnesses) == 36, len(witnesses)
    disjoint_pairs = [(a, b) for i, a in enumerate(witnesses) for b in witnesses[i + 1:]
                      if a & b == 0]
    assert not disjoint_pairs
    # two vertex-disjoint simple cycles: 0-1-4-0 and 2-5-3-2? check edges 2-5,5-3,3-2 yes
    cyc1 = [0, 1, 4]
    cyc2 = [2, 6, 7]
    cyc3 = [6, 7, 4]
    for cyc in (cyc1, cyc2):
        for i in range(len(cyc)):
            a, b = cyc[i], cyc[(i + 1) % len(cyc)]
            assert (min(a, b), max(a, b)) in EDGES
    assert set(cyc1).isdisjoint(cyc2)
    # four disjoint S-T direct edges certify the Menger separator number 4
    paths = [(0, 7), (1, 4), (2, 6), (3, 5)]
    assert all((min(a, b), max(a, b)) in EDGES for a, b in paths)
    assert len({a for a, _ in paths}) == 4 and len({b for _, b in paths}) == 4
    entropy = []
    for n in (10 ** 4, 10 ** 6):
        d = int(n / ((n.bit_length() - 1) * 2))
        exponent = 2 * d * __import__("math").log(__import__("math").e * n / d) / n
        entropy.append({"n": n, "d": d, "exponent_per_vertex_upper": exponent,
                        "d_over_n": d / n})
        assert exponent < 0.5
    payload = {
        "graph_n": N,
        "edges": EDGES,
        "S": sorted(S),
        "T": sorted(T),
        "E0": 4,
        "d": 4,
        "pfds_smaller_than_4": small_bad,
        "n_minimal_witnesses": len(witnesses),
        "beta_witness_packing": 1,
        "nu_true_cycle_packing_lower_bound": 2,
        "disjoint_witness_pairs": len(disjoint_pairs),
        "four_disjoint_ST_edges": paths,
        "independent_pf_engine": "component edge count plus inclusion-minimality",
        "entropy_examples": entropy,
        "controls": {
            "S_is_pf": True,
            "T_is_pf": True,
            "empty_graph_pf_engine": pf_independent(0),
            "K4_nonpf_engine": not pf_independent(mask_of({0, 1, 2, 4})),
        },
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=1), encoding="utf-8")
    print(json.dumps({k: payload[k] for k in
                      ("E0", "d", "n_minimal_witnesses", "beta_witness_packing",
                       "nu_true_cycle_packing_lower_bound", "pfds_smaller_than_4")},
                     ensure_ascii=False))
    print("written", OUT)


if __name__ == "__main__":
    main()
