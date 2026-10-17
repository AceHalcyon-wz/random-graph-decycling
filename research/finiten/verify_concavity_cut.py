# -*- coding: utf-8 -*-
"""R1075: cut-structure test for the log-concavity failure.

Observed (R1072/R1074): weak log-concavity N_k^2 >= N_{k-1}N_{k+1} fails on
  n=8 : K_{2,6} + two leaf-triangles,  vertex connectivity kappa = 2.
Hypothesis (R1075): the failure is a SMALL-BALANCED-VERTEX-CUT phenomenon
  (same family that produces gap = Theta(n) in 3.4 and kills conj:ULC-pf in E-14),
  so on graphs with no O(1)-balanced cut (ER 2-core / expanders) it should NOT occur.

Test: N_pf via the already-gated batched zeta machine; kappa via networkx.

usage: python research/finiten/verify_concavity_cut.py
ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
import networkx as nx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                                       # noqa: E402
from research.finiten.verify_hqconcave_exhaustive import (            # noqa: E402
    prep, run_batch)


def test_graph(n, edges, pc, C, MEMBER):
    E = len(list(itertools.combinations(range(n), 2)))
    all_e = list(itertools.combinations(range(n), 2))
    idx = {e: j for j, e in enumerate(all_e)}
    Gm = np.zeros((1, E), dtype=np.float32)
    for e in edges:
        Gm[0, idx[tuple(sorted(e))]] = 1.0
    Npf, viol, margin, karg = run_batch(n, Gm, pc, C, MEMBER)
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from([tuple(sorted(e)) for e in edges])
    kappa = nx.node_connectivity(G) if n > 1 else 0
    return (Npf[0].astype(int).tolist(), int(viol[0]), float(margin[0]), int(karg[0]),
            int(kappa))


def main():
    res = {"rows": []}
    print("family                          n  kappa  viol  margin   argmax_k  N_k",
          flush=True)

    def report(tag, n, edges):
        pc, C, MEMBER, E = prep(n)
        N, v, m, k, kap = test_graph(n, edges, pc, C, MEMBER)
        print("%-30s %2d  %2d    %2d   %.4f   %2d       %s"
              % (tag, n, kap, v, m if math.isfinite(m) else -1, k, N), flush=True)
        res["rows"].append({"family": tag, "n": n, "kappa": kap, "viol": v,
                            "margin": m, "k": k, "N": N,
                            "edges": [list(e) for e in edges]})
        return v

    # --- family 1: K_{2,q} + t disjoint triangles on the remaining leaves -------
    vtot = 0
    for q in (3, 4, 5, 6, 7):
        for t in (0, 1, 2):
            n = 2 + q + 3 * t
            if n > 16:
                continue
            edges = [(0, 2 + i) for i in range(q)] + [(1, 2 + i) for i in range(q)]
            for j in range(t):
                a = 2 + q + 3 * j
                edges += [(a, a + 1), (a + 1, a + 2), (a, a + 2)]
            vtot += report("K_{2,%d}+%d tri" % (q, t), n, edges)

    # --- family 2: the recorded n=8 counterexample ------------------------------
    ce = [(0, 2), (0, 3), (0, 4), (0, 5), (0, 6), (0, 7), (1, 2), (1, 3), (1, 4),
          (1, 5), (1, 6), (1, 7), (2, 3), (2, 7), (3, 7), (4, 5), (4, 6), (5, 6)]
    report("counterexample n=8", 8, ce)

    # --- family 3: ER G(n, 3/n), n = 10..18 (expander-like, no small cut) -------
    # NOTE: prep(n) allocates C of shape (E,2^n) -> call it ONCE per n (n<=18).
    rng = np.random.default_rng(7)
    for n in (10, 12, 14, 16, 18):
        pc, C, MEMBER, E = prep(n)
        vs, kaps = 0, []
        for _ in range(120):
            p = 3.0 / n
            edges = [e for e in itertools.combinations(range(n), 2)
                     if rng.random() < p]
            N, v, m, k, kap = test_graph(n, edges, pc, C, MEMBER)
            vs += v
            kaps.append(kap)
        print("ER c=3 n=%2d (120 samples)      viol_total=%d   kappa_min=%d"
              % (n, vs, min(kaps)), flush=True)
        res["rows"].append({"family": "ER c=3", "n": n, "samples": 120,
                            "viol": vs, "kappa_min": int(min(kaps))})
        vtot += vs

    # --- family 4: disjoint triangles (many unicyclic components, big cut) ------
    for t in (2, 3):
        n = 3 * t
        edges = []
        for j in range(t):
            a = 3 * j
            edges += [(a, a + 1), (a + 1, a + 2), (a, a + 2)]
        vtot += report("%d disjoint triangles" % t, n, edges)

    res["violations_total"] = vtot
    p = out("finiten", "verify_concavity_cut.json")
    Path(p).write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print("\nTOTAL violations in structured families = %d" % vtot, flush=True)
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
