# -*- coding: utf-8 -*-
"""R1076: the violating family, parametrised.

Minimal counterexample (R1074) = 2 hubs + 2 leaf-triangles (n=8).  Test the family
   H_t := two hubs 0,1 adjacent to all leaves; leaves = t disjoint triangles
           (n = 2 + 3t).
and the ER-motif count: expected number of such configurations in G(n,c/n) is
   ~ n^{2+3t} * (c/n)^{2*3t + 3t} = c^{3t}... -> n^{-(4t-2)} -> 0
so ER whp contains none of them (this is the structural reason ER-side concavity
survives).  Also test the "hub + one big cycle through leaves" variant.

ASCII-only source (D-79); output via decycling.paths.out (D-56).
"""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from decycling.paths import out                                       # noqa: E402
from research.finiten.verify_hqconcave_exhaustive import prep, run_batch   # noqa: E402


def test(n, edges):
    pc, C, MEMBER, E = prep(n)
    all_e = list(itertools.combinations(range(n), 2))
    idx = {e: j for j, e in enumerate(all_e)}
    Gm = np.zeros((1, E), dtype=np.float32)
    for e in edges:
        Gm[0, idx[tuple(sorted(e))]] = 1.0
    Npf, viol, margin, karg = run_batch(n, Gm, pc, C, MEMBER)
    return Npf[0].astype(int).tolist(), int(viol[0]), float(margin[0]), int(karg[0])


def main():
    res = {"hub_triangles": [], "hub_cycle": []}
    print("=== H_t: 2 hubs + t leaf-triangles  (n = 2+3t) ===", flush=True)
    print("  t   n   viol  margin  argmax_k  N_k", flush=True)
    for t in (1, 2, 3, 4, 5):
        n = 2 + 3 * t
        edges = [(0, 2 + i) for i in range(3 * t)] + [(1, 2 + i) for i in range(3 * t)]
        for j in range(t):
            a = 2 + 3 * j
            edges += [(a, a + 1), (a + 1, a + 2), (a, a + 2)]
        N, v, m, k = test(n, edges)
        print("  %2d  %2d   %2d   %.4f   %2d       %s" % (t, n, v, m, k, N), flush=True)
        res["hub_triangles"].append({"t": t, "n": n, "viol": v, "margin": m,
                                     "k": k, "N": N})

    print("\n=== H'_t: 2 hubs + one leaf-cycle of length 3t ===", flush=True)
    for t in (1, 2, 3, 4):
        n = 2 + 3 * t
        L = 3 * t
        edges = [(0, 2 + i) for i in range(L)] + [(1, 2 + i) for i in range(L)]
        for j in range(L):
            edges.append((2 + j, 2 + (j + 1) % L))
        N, v, m, k = test(n, edges)
        print("  %2d  %2d   %2d   %.4f   %2d       %s" % (t, n, v, m, k, N), flush=True)
        res["hub_cycle"].append({"t": t, "n": n, "viol": v, "margin": m, "k": k, "N": N})

    p = out("finiten", "verify_concavity_family.json")
    Path(p).write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    print("-> " + str(p), flush=True)


if __name__ == "__main__":
    main()
