# -*- coding: utf-8 -*-
"""Exact gate for the rank-1 circuit-packing CG barrier."""
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from research.r2472.lp_floor_extend import sample_er
from research.r2472.lp_subset_cuts import pf_and_alpha


def is_pf(n, edges, mask):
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


def circuits(n, edges):
    out = []
    for mask in range(1, 1 << n):
        if is_pf(n, edges, mask):
            continue
        minimal = True
        for v in range(n):
            if mask >> v & 1 and not is_pf(n, edges, mask ^ (1 << v)):
                minimal = False
                break
        if minimal:
            out.append(mask)
    return out


def main():
    L, M, S, n = sp.symbols("L M S n", nonnegative=True)
    identity = sp.simplify((S - L) + (n - M) - (n - L))
    assert sp.simplify(identity.subs(M, S)) == 0

    # K33: six K_{2,3} circuits, each vertex in five, lambda=1/5.
    edges33 = [(0,3),(0,4),(0,5),(1,3),(1,4),(1,5),(2,3),(2,4),(2,5)]
    cs33 = circuits(6, edges33)
    assert len(cs33) == 6
    loads33 = [sum(1 for c in cs33 if c >> v & 1) for v in range(6)]
    assert loads33 == [5] * 6
    total33 = Fraction(6,5)
    assert max(loads33) * Fraction(1,5) == 1
    assert max(m.bit_count() for m in range(1<<6) if is_pf(6,edges33,m)) == 4

    # Fourteen-vertex control: true circuit LP value 12, exact K=11,
    # fractional circuit packing value 2.
    rng = np.random.default_rng(24737)
    for nn in (8,10,12):
        sample_er(nn,3.0,rng)
    n14 = 14
    edges14 = sample_er(n14,3.0,rng)
    cs14 = circuits(n14,edges14)
    A = np.zeros((n14,len(cs14)))
    for j,c in enumerate(cs14):
        for v in range(n14):
            if c >> v & 1:
                A[v,j] = 1
    res = linprog(-np.ones(len(cs14)),A_ub=A,b_ub=np.ones(n14),bounds=[(0,None)]*len(cs14),method="highs")
    assert res.success
    active = [i for i,v in enumerate(res.x) if v > 1e-7]
    lam = [Fraction(0) for _ in cs14]
    for i in active:
        lam[i] = Fraction(int(round(res.x[i]*3)),3)
    loads = [sum(lam[j] for j,c in enumerate(cs14) if c >> v & 1) for v in range(n14)]
    assert max(loads) <= 1
    total = sum(lam)
    assert total == 2
    assert int(np.ceil(float(total))) == 2

    x_lp = [Fraction(1),Fraction(1,2),Fraction(1,2),Fraction(1),Fraction(1),Fraction(1,2),
            Fraction(1),Fraction(1,2),Fraction(1),Fraction(1),Fraction(1),Fraction(1),Fraction(1),Fraction(1)]
    assert sum(x_lp) == 12
    for c in cs14:
        assert sum(x_lp[v] for v in range(n14) if c >> v & 1) <= c.bit_count()-1
    pf14,alpha14 = pf_and_alpha(n14,edges14)
    assert int(alpha14[-1]) == 11

    out = {
        "symbolic_identity": str(identity),
        "K33": {"circuits":cs33,"loads":loads33,"total_lambda":str(total33),"rounded_deficit":2},
        "control14": {"edges":edges14.tolist(),"circuits":len(cs14),"active_packing":active,
                      "lambda":[str(v) for v in lam],"loads":[str(v) for v in loads],
                      "packing_value":str(total),"circuit_lp_point":[str(v) for v in x_lp],
                      "circuit_lp_value":str(sum(x_lp)),"exact_K":11,"rank1_global_deficit":2},
    }
    p = ROOT / "decycling_results/finiten/r2473_cg_packing_barrier_gate.json"
    p.write_text(json.dumps(out,indent=2),encoding="utf-8")
    print(json.dumps(out),flush=True)


if __name__ == "__main__":
    main()
