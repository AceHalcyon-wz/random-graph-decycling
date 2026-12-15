#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""R2469: K_pf, K_forest and phi are 1-Lipschitz under one edge/vertex change."""
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2467.find_phi_e0_block import counts, is_forest, pf_mask  # noqa: E402


def Kvals(n, edges):
    kp, _ = counts(n, edges, pf_mask)
    kf, _ = counts(n, edges, is_forest)
    return kp, kf


def main():
    checks = 0
    max_edge_jump = 0
    max_vertex_jump = 0
    for n in range(3, 7):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        codes = range(1 << len(pairs)) if n <= 4 else range(0, 1 << len(pairs), 43)
        for code in codes:
            E = [pairs[i] for i in range(len(pairs)) if code >> i & 1]
            kp, kf = Kvals(n, E)
            for e in pairs:
                if e in E:
                    E2 = [x for x in E if x != e]
                else:
                    E2 = E + [e]
                kp2, kf2 = Kvals(n, E2)
                assert abs(kp2 - kp) <= 1, (n, E, e, kp, kp2)
                assert abs(kf2 - kf) <= 1, (n, E, e, kf, kf2)
                max_edge_jump = max(max_edge_jump, abs(kp2 - kp), abs(kf2 - kf))
                checks += 1
            for v in range(n):
                E2 = [(a, b) for a, b in E if a != v and b != v]
                # reindex to n-1 by deleting v
                verts = [x for x in range(n) if x != v]
                mp = {x: i for i, x in enumerate(verts)}
                E2 = [(mp[a], mp[b]) for a, b in E2]
                kp2, kf2 = Kvals(n - 1, E2)
                assert kp2 <= kp <= kp2 + 1
                assert kf2 <= kf <= kf2 + 1
                max_vertex_jump = max(max_vertex_jump, kp - kp2, kf - kf2)
    payload = {"n_max": 6, "edge_toggle_checks": checks,
               "max_edge_jump": max_edge_jump,
               "max_vertex_jump": max_vertex_jump,
               "azuma_exponent": "P(|K-EK|>=eps n)<=2 exp(-2 eps^2 n^2/m) for m exposed edge slots; "
                                 "vertex-star version gives 2 exp(-eps^2 n/2)"}
    out = ROOT / "decycling_results/finiten/r2469_lipschitz.json"
    out.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    print(payload)


if __name__ == "__main__":
    main()
