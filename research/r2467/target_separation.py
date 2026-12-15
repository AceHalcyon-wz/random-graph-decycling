#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""R2467: phi=E0 and exponential top-layer multiplicity can coexist."""
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2467.find_phi_e0_block import counts, is_forest, pf_mask  # noqa: E402

BLOCK_EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]


def main():
    rows = []
    for q in range(1, 5):
        n = 4 * q
        edges = []
        for block in range(q):
            off = 4 * block
            edges += [(off + a, off + b) for a, b in BLOCK_EDGES]
        Kpf, pf_sets = counts(n, edges, pf_mask)
        Kf, f_sets = counts(n, edges, is_forest)
        assert Kpf == Kf == 3 * q
        assert len(pf_sets) == 4 ** q
        E0 = n - Kpf
        phi = n - Kf
        assert E0 == phi == q
        gamma = math.log(len(pf_sets)) / n
        rows.append({"q": q, "n": n, "Kpf": Kpf, "Kf": Kf,
                     "E0": E0, "phi": phi, "N_K": len(pf_sets),
                     "gamma_n": gamma})
        print(rows[-1])
    gamma = math.log(4) / 4
    assert abs(rows[-1]["gamma_n"] - gamma) < 1e-12
    payload = {
        "family": "disjoint union of q copies of K4 minus edge (2,3)",
        "block_n": 4, "block_Kpf": 3, "block_Kf": 3, "block_Npf": 4,
        "E0_over_n": 1 / 4, "phi_over_n": 1 / 4,
        "phi_minus_E0": 0,
        "N_K_formula": "4^q", "gamma": gamma,
        "conclusion": "General graph sequences can have phi=E0 and exponential N_K; "
                      "the ER fixed-physical-point/Bethe equivalence is not a universal "
                      "density-vs-top-entropy identity.",
        "ER_typical_counterexample": False,
    }
    out = ROOT / "decycling_results" / "finiten" / "r2467_target_separation.json"
    out.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    print("gamma", gamma, "written", out)


if __name__ == "__main__":
    main()
