# -*- coding: utf-8 -*-
"""Generate rank-1 CG cuts from triples of minimal circuits."""
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2472.lp_cut_large import candidate_masks
from research.r2472.lp_cut_small import solve_with_cuts


def is_pf_mask(n, edges, mask):
    parent = list(range(n))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    vc = [0] * n
    ec = [0] * n
    for v in range(n):
        if mask >> v & 1:
            vc[v] = 1
    for a, b in edges:
        a = int(a); b = int(b)
        if not (mask >> a & 1 and mask >> b & 1):
            continue
        ra, rb = find(a), find(b)
        if ra == rb:
            ec[ra] += 1
        else:
            parent[rb] = ra
            vc[ra] += vc[rb]
            ec[ra] += ec[rb] + 1
    return all(vc[i] == 0 or ec[i] <= vc[i] for i in range(n))


def circuits_up_to(n, edges, R):
    masks = candidate_masks(n, edges, list(range(n)), R)
    out = []
    for mask in masks:
        if is_pf_mask(n, edges, mask):
            continue
        minimal = True
        for v in range(n):
            if mask >> v & 1 and not is_pf_mask(n, edges, mask ^ (1 << v)):
                minimal = False
                break
        if minimal:
            out.append(mask)
    return out


def triple_cut(c1, c2, c3):
    union = c1 | c2 | c3
    coeff = {}
    odd = 0
    for v in range(union.bit_length()):
        if union >> v & 1:
            m = ((c1 >> v) & 1) + ((c2 >> v) & 1) + ((c3 >> v) & 1)
            coeff[v] = (m + (m & 1)) // 2
            odd += m & 1
    rhs = (c1.bit_count() + c2.bit_count() + c3.bit_count() - 3 + odd) // 2
    return coeff, rhs


def main():
    # Control on the six-vertex obstruction.
    H = [(0,1),(0,2),(0,3),(1,2),(1,3),(1,4),(1,5),(2,3),(2,4)]
    hc = circuits_up_to(6, H, 6)
    control = []
    for tri in itertools.combinations(hc, 3):
        coeff, rhs = triple_cut(*tri)
        lhs = sum(Fraction(coeff.get(v, 0)) * Fraction(1,2) for v in [0,3,4]) + coeff.get(1,0) + coeff.get(2,0)
        if lhs > rhs:
            control.append({"circuits": tri, "coeff": coeff, "rhs": rhs, "lhs": str(lhs)})
    rng = np.random.default_rng(24732)
    n = 200
    edges = sample_er(n, 3.0, rng); u, v = edges[:,0], edges[:,1]
    cuts = []; rounds = []; t0 = time.time()
    for it in range(4):
        lp, x = solve_with_cuts(n, u, v, cuts)
        circ = circuits_up_to(n, edges, 7)
        # Keep circuits with nontrivial fractional mass, capped for triple scan.
        scored = sorted(circ, key=lambda m: -sum(x[i] for i in range(n) if m>>i&1))[:400]
        violated = []
        for tri in itertools.combinations(scored, 3):
            coeff, rhs = triple_cut(*tri)
            lhs = sum(a * x[v] for v, a in coeff.items())
            if lhs > rhs + 1e-7:
                violated.append((lhs-rhs, tri, coeff, rhs))
        violated.sort(reverse=True)
        if not violated:
            rounds.append({"round":it,"lp":lp,"circuits":len(circ),"new_cuts":0}); break
        for excess,tri,coeff,rhs in violated[:50]:
            # Encode the cut as a dense mask/rhs pair only when coeff is 0/1;
            # otherwise store it separately is not supported by solve_with_cuts.
            # For now record diagnostics without adding non-0/1 cuts.
            pass
        rounds.append({"round":it,"lp":lp,"circuits":len(circ),"violated":len(violated),
                       "max_violation":violated[0][0]})
        break
    out = {"control": control, "n": n, "rounds": rounds, "sec": time.time()-t0}
    p = ROOT / "decycling_results/finiten/r2472_cg_triple_cuts.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


from fractions import Fraction

if __name__ == "__main__":
    main()
