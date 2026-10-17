# -*- coding: utf-8 -*-
"""R1291b: CORRECTED GAP-4 comparison (fixes the M-convention erratum of r1291).

Erratum: r1291 used tree component -> (v-1). The authoritative lemma (R746, gated
32767 cases) and the raw definition (injections tau: E(G[A]) -> V(A), tau(e) in e,
distinct images) both give tree component -> v (v root choices); unicyclic -> 2.
Hand-verified: single edge -> 2; path-3 -> 3.

This script recomputes Z_set, Z_or, R = ln(Z_or/Z_set), R/n on the same lambda
grid [0.2,0.5,1,2,5,12.182494,100] for the relevant families and prints the
corrected headline numbers.

ASCII only.  Run: python -u research/r1291b_gap4_corrected.py
"""
import itertools
import json
import math
import sys
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parents[1]
LAMS = [0.2, 0.5, 1.0, 2.0, 5.0, 12.182494, 100.0]


def comps_of(n, edges, Sub):
    par = list(range(n))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for (i, j) in Sub:
        ri, rj = find(i), find(j)
        if ri != rj:
            par[ri] = rj
    v = {}
    e = {}
    for x in range(n):
        r = find(x)
        v[r] = v.get(r, 0) + 1
    for (i, j) in Sub:
        r = find(i)
        e[r] = e.get(r, 0) + 1
    return v, e


def M_correct(n, edges, Sub):
    """injection count formula: tree -> v, unicyclic -> 2; None if not pseudoforest."""
    v, e = comps_of(n, edges, Sub)
    M = 1
    for r, vs in v.items():
        es = e.get(r, 0)
        if es > vs:
            return None
        M *= 2 if es == vs else vs
    return M


def M_wrong(n, edges, Sub):
    """the r1291 rule (tree -> v-1, singleton -> 1) for comparison."""
    v, e = comps_of(n, edges, Sub)
    M = 1
    for r, vs in v.items():
        es = e.get(r, 0)
        if es > vs:
            return None
        if es == vs:
            M *= 2
        else:
            M *= max(1, vs - 1)
    return M


def brute_injection_count(n, edges, Sub):
    """direct enumeration of injections tau: E(Sub) -> V, tau(e) in e, distinct."""
    cnt = 0
    m = len(Sub)
    for tgt in itertools.permutations(range(n), m):
        ok = True
        for idx, (i, j) in enumerate(Sub):
            if tgt[idx] != i and tgt[idx] != j:
                ok = False
                break
        if ok:
            cnt += 1
    return cnt


def zor(n, edges, rule):
    Zs = [0.0] * len(LAMS)
    Zo = [0.0] * len(LAMS)
    m = len(edges)
    for r in range(m + 1):
        for Sub in itertools.combinations(edges, r):
            M = rule(n, edges, Sub)
            if M is None:
                continue
            for li, lam in enumerate(LAMS):
                w = lam ** r
                Zs[li] += w
                Zo[li] += M * w
    return Zs, Zo


def main():
    # ---------- gate: brute-force injections vs formula (n<=6, all subsets of some graphs)
    rng_gate = 0
    mism = 0
    for G in nx.graph_atlas_g():
        n = G.number_of_nodes()
        if n > 6 or n < 2:
            continue
        edges = list(G.edges())
        if not edges:
            continue
        for r in range(len(edges) + 1):
            for Sub in itertools.combinations(edges, r):
                a = M_correct(n, edges, Sub)
                if a is None:
                    continue
                b = brute_injection_count(n, edges, Sub)
                rng_gate += 1
                if a != b:
                    mism += 1
                    if mism <= 3:
                        print("  gate mismatch:", n, Sub, "formula", a, "brute", b)
    print("[G-inj] injection-count gate: %d checks, mismatches = %d" % (rng_gate, mism))

    # ---------- key families
    out = {"round": "R1291b", "date": "2026-10-07", "lams": LAMS,
           "erratum": "r1291 used M: tree->(v-1); correct is tree->v (R746 lemma + injection definition)",
           "families": {}}
    def family(name, G):
        n = G.number_of_nodes()
        edges = sorted(G.edges())
        Zs, Zo = zor(n, edges, M_correct)
        Zsw, Zow = zor(n, edges, M_wrong)
        row = {"n": n,
               "R_per_n": [math.log(Zo[i] / Zs[i]) / n for i in range(len(LAMS))],
               "R_per_n_wrong": [math.log(Zow[i] / Zsw[i]) / n for i in range(len(LAMS))]}
        out["families"][name] = row
        print("%s:" % name)
        print("  correct R/n:", [round(x, 4) for x in row["R_per_n"]])
        print("  r1291   R/n:", [round(x, 4) for x in row["R_per_n_wrong"]])
    for n in (6, 8, 10, 12, 14):
        family("C%d" % n, nx.cycle_graph(n))
    family("P14", nx.path_graph(14))
    for m in (3, 5):
        family("K2_%d" % m, nx.complete_bipartite_graph(2, m))
    family("K5", nx.complete_graph(5))

    # ---------- lambda=100 asymptotics on rings: R vs log M(A_max)
    print("[lam=100] R and log M(A_max):")
    for n in (6, 8, 10, 12, 14):
        row = out["families"]["C%d" % n]
        print("  C%d: R(100)=%.4f  log2=%.4f  R per n=%.4f"
              % (n, row["R_per_n"][6] * n, math.log(2), row["R_per_n"][6]))

    fp = ROOT / "decycling_results" / "finiten" / "r1291b_gap4_corrected.json"
    fp.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("->", fp)


if __name__ == "__main__":
    main()
