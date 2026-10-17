# -*- coding: utf-8 -*-
"""R1289 (x7-probe): test the reconstructed BGT-style marginal-move
same-sign lemma for E_0 (pseudoforest deletion number).

Background. For a Bayati-Gamarnik-Tetali (arXiv:0912.2444, Ann. Probab.
41(6) 2013) style interpolation limit proof for E_0(G(n, m)) with
m = round(c n), one needs a definite sign of the expected change of E_0
when an inside edge of a split (V1, V2) is replaced by a cross pair.
Per graph the change equals

    d(H, e, s) = E_0(H - e + s) - E_0(H)

where H contains e and not s, e is an inside edge and s a cross pair.
A witnessing partition (e inside, s crossing, both parts nonempty)
exists for every pair (e present, s absent), e != s; hence the
strongest partition-free form of the reconstructed lemma is:

  RL(A): for every finite simple graph H, every e in E(H),
         every s not in E(H):   d(H, e, s) >= 0.
  RL(B): the same with d <= 0.

RL(A) makes a_n = E[E_0(G(n, round(c n)))] superadditive (Fekete =>
a_n / n converges); RL(B) would make it subadditive. Either sign
suffices for limit existence; the point is that a single sign must
hold. This script counts violations of RL(A) and RL(B).

  part 1: exhaustive, all connected atlas graphs with 2 <= n <= 6,
          all pairs (e present, s absent).
  part 2: distributional average of d for uniform random m-edge
          graphs, n = 5 (exhaustive over all m-edge graphs) and
          n = 6 (sampled).
  part 3 (the corrected reconstruction): fix a split (V1, V2), fix
          the number of edges m and the number of cross edges k;
          reduce to uniform m-edge graphs with exactly k cross edges
          and test whether E[E_0] is monotone in k.  This is the
          "matched edge-count bookkeeping" version of the marginal
          move: a uniform m-edge graph with k+1 cross edges against
          one with k cross edges.  Part 2 is killed by the involution
          (H, e, s) -> (H - e + s, s, e): for fixed m, averaged over
          ALL m-edge graphs the swap change is exactly 0; fixing the
          cross count k breaks the involution pairing and is the only
          form that can carry a strict sign.

E_0 is imported from research/r1287_e0_admissibility.py (Lipschitz-1,
per-split superadditive, additive over disjoint unions).

ASCII only. Run: python research/r1289_x7_probe.py
"""
import itertools
import json
import random
import sys
from pathlib import Path

import networkx as nx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from r1287_e0_admissibility import E0  # noqa: E402


_CACHE = {}


def e0(n, edges):
    key = (n, frozenset(edges))
    v = _CACHE.get(key)
    if v is None:
        v = E0(n, sorted(key[1]))
        _CACHE[key] = v
    return v


def pair(x, y):
    return (x, y) if x < y else (y, x)


def part1(n_max=6, max_examples=5):
    res = {"graphs": 0, "pairs": 0, "d_neg": 0, "d_zero": 0, "d_pos": 0,
           "viol_RL_A": 0, "viol_RL_B": 0, "examples_viol_RL_A": [],
           "examples_viol_RL_B": [], "per_n": {}}
    Gs = [g for g in nx.graph_atlas_g()
          if 2 <= g.number_of_nodes() <= n_max and nx.is_connected(g)]
    for G in Gs:
        res["graphs"] += 1
        n = G.number_of_nodes()
        pn = res["per_n"].setdefault(n, {"graphs": 0, "pairs": 0,
                                         "d_neg": 0, "d_pos": 0})
        pn["graphs"] += 1
        E = frozenset(pair(u, v) for (u, v) in G.edges())
        nodes = sorted(G.nodes())
        pairs_all = [pair(u, v) for (u, v) in itertools.combinations(nodes, 2)]
        base = e0(n, E)
        g6 = nx.to_graph6_bytes(G, header=False).decode().strip()
        for e in sorted(E):
            for s in pairs_all:
                if s in E or s == e:
                    continue
                E2 = set(E)
                E2.remove(e)
                E2.add(s)
                d = e0(n, frozenset(E2)) - base
                res["pairs"] += 1
                pn["pairs"] += 1
                if d < 0:
                    res["d_neg"] += 1
                    res["viol_RL_A"] += 1
                    pn["d_neg"] += 1
                    if len(res["examples_viol_RL_A"]) < max_examples:
                        res["examples_viol_RL_A"].append(
                            {"n": n, "graph6": g6, "edges": sorted(E),
                             "e": e, "s": s, "d": d})
                elif d == 0:
                    res["d_zero"] += 1
                else:
                    res["d_pos"] += 1
                    res["viol_RL_B"] += 1
                    pn["d_pos"] += 1
                    if len(res["examples_viol_RL_B"]) < max_examples:
                        res["examples_viol_RL_B"].append(
                            {"n": n, "graph6": g6, "edges": sorted(E),
                             "e": e, "s": s, "d": d})
    return res


def dist_check(n, m, trials=None, seed=1289):
    """Average d over uniform random m-edge graphs on n nodes.

    trials=None: exhaustively enumerate all C(C(n,2), m) graphs.
    """
    all_pairs = [pair(u, v) for (u, v) in itertools.combinations(range(n), 2)]
    if trials is None:
        graphs = list(itertools.combinations(all_pairs, m))
        tag = "exhaustive"
    else:
        rng = random.Random(seed)
        graphs = [tuple(rng.sample(all_pairs, m)) for _ in range(trials)]
        tag = "sampled"
    stat = {"n": n, "m": m, "mode": tag, "graphs": len(graphs), "pairs": 0,
            "d_neg": 0, "d_zero": 0, "d_pos": 0, "sum_d": 0,
            "min_d": None, "max_d": None}
    for ed in graphs:
        E = frozenset(ed)
        base = e0(n, E)
        for e in ed:
            for s in all_pairs:
                if s in E:
                    continue
                E2 = set(E)
                E2.remove(e)
                E2.add(s)
                d = e0(n, frozenset(E2)) - base
                stat["pairs"] += 1
                stat["sum_d"] += d
                stat["min_d"] = d if stat["min_d"] is None else min(stat["min_d"], d)
                stat["max_d"] = d if stat["max_d"] is None else max(stat["max_d"], d)
                if d < 0:
                    stat["d_neg"] += 1
                elif d == 0:
                    stat["d_zero"] += 1
                else:
                    stat["d_pos"] += 1
    stat["mean_d"] = stat["sum_d"] / max(1, stat["pairs"])
    return stat


def part3(n, ms, splits, verbose=False):
    """Monotonicity of E[E_0] in the number of cross edges.

    For a fixed split (V1, V2) and fixed edge count m, enumerate all
    m-edge graphs on n nodes, group by k = number of cross edges, and
    record the mean of E_0 in each group.  Verdict per (split, m):
    increasing / decreasing / mixed / single-point.
    """
    all_pairs = [pair(u, v) for (u, v) in itertools.combinations(range(n), 2)]
    out = {"n": n, "cases": []}
    for (a, b) in splits:
        V1 = set(range(a))
        V2 = set(range(a, n))
        crossset = set(p for p in all_pairs
                       if (p[0] in V1) != (p[1] in V1))
        for m in ms:
            acc = {}
            for ed in itertools.combinations(all_pairs, m):
                E = frozenset(ed)
                k = sum(1 for p in E if p in crossset)
                lst = acc.setdefault(k, [0, 0])
                lst[0] += e0(n, E)
                lst[1] += 1
            ks = sorted(acc)
            means = [acc[k][0] / acc[k][1] for k in ks]
            if len(ks) < 2:
                verdict = "single-point"
            else:
                inc = all(means[i] <= means[i + 1]
                          for i in range(len(means) - 1))
                dec = all(means[i] >= means[i + 1]
                          for i in range(len(means) - 1))
                if inc and dec:
                    verdict = "flat"
                elif inc:
                    verdict = "increasing"
                elif dec:
                    verdict = "decreasing"
                else:
                    verdict = "mixed"
            case = {"split": [a, b], "m": m, "verdict": verdict,
                    "by_k": [{"k": k, "count": acc[k][1],
                              "mean_E0": acc[k][0] / acc[k][1]}
                             for k in ks]}
            out["cases"].append(case)
            if verbose:
                print("  n=%d split=%d+%d m=%d: %s" % (n, a, b, m, verdict))
    return out


def main():
    p1 = part1()
    p2 = [dist_check(5, 5, trials=None),
          dist_check(6, 6, trials=120),
          dist_check(6, 7, trials=120)]
    p3 = [part3(5, (3, 4, 5), ((1, 4), (2, 3)), verbose=True),
          part3(6, (5, 6, 7), ((1, 5), (2, 4), (3, 3)), verbose=True)]

    verd = {}
    for blk in p3:
        for c in blk["cases"]:
            key = c["verdict"]
            verd[key] = verd.get(key, 0) + 1

    if p1["viol_RL_A"] == 0 and p1["viol_RL_B"] > 0:
        verdict = "RL(A) survives exhaustive n<=6 check (0 violations)"
    elif p1["viol_RL_B"] == 0 and p1["viol_RL_A"] > 0:
        verdict = "RL(B) survives exhaustive n<=6 check (0 violations)"
    elif p1["viol_RL_A"] == 0 and p1["viol_RL_B"] == 0:
        verdict = "d=0 on all n<=6 pairs; sign uninformative but no violation"
    else:
        verdict = "deterministic per-graph sign FAILS on n<=6 " \
                  "(both signs occur); uniform-over-m average is exactly 0 " \
                  "by the involution (H,e,s)<->(H-e+s,s,e); see part3 for " \
                  "the fixed-cross-count version"

    out = {"round": "R1289", "date": "2026-10-07",
           "what": "probe of reconstructed BGT-style marginal-move "
                   "same-sign lemma for E_0",
           "lemma_RL_A": "E_0(H - e + s) >= E_0(H) for all simple H, "
                         "e in E(H), s not in E(H)",
           "lemma_RL_B": "same with <= 0",
           "witness_partition_note": "for every (e present, s absent), "
                                     "e != s, a partition with e inside "
                                     "and s crossing exists; so the "
                                     "partition-free pair enumeration is "
                                     "the right test of the strongest form",
           "involution_note": "sum of d over all (H, e, s) with fixed edge "
                              "count m is exactly 0 (bijection "
                              "(H,e,s)->(H-e+s,s,e)); hence no "
                              "unconditioned distributional sign exists",
           "part1_exhaustive_connected_atlas_n_le_6": p1,
           "part2_distributional": p2,
           "part3_fixed_cross_count": p3,
           "part3_verdict_counts": verd,
           "verdict": verdict}
    p = ROOT / "decycling_results" / "finiten" / "r1289_x7_probe.json"
    p.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("part1: graphs=%d pairs=%d d_neg=%d d_pos=%d d_zero=%d"
          % (p1["graphs"], p1["pairs"], p1["d_neg"], p1["d_pos"], p1["d_zero"]))
    print("RL(A) violations: %d ; RL(B) violations: %d"
          % (p1["viol_RL_A"], p1["viol_RL_B"]))
    for s in p2:
        print("dist n=%d m=%d [%s] graphs=%d pairs=%d mean_d=%.4f "
              "min_d=%s max_d=%s neg=%d pos=%d"
              % (s["n"], s["m"], s["mode"], s["graphs"], s["pairs"],
                 s["mean_d"], s["min_d"], s["max_d"], s["d_neg"], s["d_pos"]))
    print("part3 cross-count monotonicity verdicts:", verd)
    print("VERDICT:", verdict)
    print("->", p)


if __name__ == "__main__":
    main()
