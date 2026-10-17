# -*- coding: utf-8 -*-
"""R1322 (part 1): audit of the class-refined identities.

For random networks (e0=(0,2), terminals (1,3)):
  per-forest tally:
    G0 = weight{u~v false (in F0), a~b or cross}   (F0 = forest avoiding e0)
    B1 = weight{a~b, e0 in F}
  candidate identities:
    (P1) G0 == B1                        [two-point/deletion-contraction guess]
    (P2) A1 * G0 == a3_0 * B1            [observed in R1320 gate3]
    (P3) A1 == a3_0 ?
"""
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS  # noqa: E402
from research.r1320_star_cone import (  # noqa: E402
    state_of, X_of_state, FLAGS, aggregates,
)
from research.r1292_digon_gate import forest_masks_and_conn  # noqa: E402


def tally(nv, edges, e_idx, wts):
    Ed3 = [(u, v, 1) for (u, v) in edges]
    masks = forest_masks_and_conn(nv, Ed3)

    def dsu(mask):
        parent = list(range(nv))

        def find(u):
            while parent[u] != u:
                u = parent[u]
            return u
        for i in range(len(edges)):
            if mask >> i & 1:
                u, v = edges[i]
                ru, rv = find(u), find(v)
                if ru != rv:
                    parent[ru] = rv
        return find

    G0 = Fraction(0)
    B1 = Fraction(0)
    A1 = Fraction(0)
    a3_0 = Fraction(0)
    wmask = {}
    for mask in masks:
        w = Fraction(1)
        for i in range(len(edges)):
            if mask >> i & 1:
                w *= wts[i]
        wmask[mask] = w
    for mask, w in wmask.items():
        find = dsu(mask)
        e_in = bool(mask >> e_idx & 1)
        m0 = mask & ~(1 << e_idx)
        find0 = dsu(m0)
        uv0 = find0(0) == find0(2)
        ab0 = find0(1) == find0(3)
        cross = ((find0(1) == find0(0) and find0(3) == find0(2)) or
                 (find0(1) == find0(2) and find0(3) == find0(0)))
        ab_full = find(1) == find(3)
        if e_in:
            if ab_full:
                B1 += w
            else:
                A1 += w
        else:
            if (not uv0) and (ab0 or cross):
                G0 += w
            if (not uv0) and (not ab0) and (not cross):
                a3_0 += w
    return G0, B1, A1, a3_0


def state_based(nv, edges, e_idx, wts):
    v = state_of(nv, edges, e_idx, wts)
    A, B, a3, G = aggregates(v)
    return G[0], B[1], A[1], a3[0]


def main():
    rng = random.Random(13220)
    rows = []
    okP1 = okP2 = okP3 = True
    for rep in range(40):
        nve = rng.choice([0, 1, 2, 3])
        nv = 4 + nve
        edges = [(0, 2)]
        for i in range(nv):
            for j in range(i + 1, nv):
                if (i, j) == (0, 2):
                    continue
                if rng.random() < 0.45:
                    edges.append((i, j))
        if len(edges) > 10:
            continue
        wts = [Fraction(rng.randint(1, 3)) for _ in range(len(edges))]
        t = tally(nv, edges, 0, wts)
        s = state_based(nv, edges, 0, wts)
        p1 = (t[0] == s[0])
        p2 = (t[2] * t[0] == t[3] * t[1])
        p3 = (t[2] == t[3])
        okP1 = okP1 and p1
        okP2 = okP2 and p2
        okP3 = okP3 and p3
        rows.append({"rep": rep, "nv": nv, "m": len(edges),
                     "tally": [str(x) for x in t],
                     "state": [str(x) for x in s],
                     "P1_G0eqB1": bool(p1), "P2_A1G0eqa3B1": bool(p2),
                     "P3_A1eqa3": bool(p3),
                     "edges": [[int(a), int(b)] for (a, b) in edges],
                     "wts": [str(x) for x in wts]})
    print("P1 (G0 == B1):", "PASS" if okP1 else "FAIL", flush=True)
    print("P2 (A1*G0 == a3_0*B1):", "PASS" if okP2 else "FAIL", flush=True)
    print("P3 (A1 == a3_0):", "PASS" if okP3 else "FAIL", flush=True)
    for r in rows:
        if not (r["P1_G0eqB1"] and r["P2_A1G0eqa3B1"] and r["P3_A1eqa3"]):
            print("  row:", r, flush=True)
    p = out("finiten", "r1322_refined_identity_audit.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump({"rows": rows}, fh, ensure_ascii=False, indent=1)
    print("saved:", p)


if __name__ == "__main__":
    main()
