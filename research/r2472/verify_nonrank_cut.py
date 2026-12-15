# -*- coding: utf-8 -*-
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

EDGES = [(0,1),(0,2),(0,3),(1,2),(1,3),(1,4),(1,5),(2,3),(2,4)]
N = 6
X = [Fraction(1,2), Fraction(1), Fraction(1), Fraction(1,2), Fraction(1,2), Fraction(0)]
A = [1,2,2,1,1,0]


def is_pf(mask):
    parent = list(range(N))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    vc = [0] * N
    ec = [0] * N
    for v in range(N):
        if mask >> v & 1:
            vc[v] = 1
    for a, b in EDGES:
        if not (mask >> a & 1 and mask >> b & 1):
            continue
        ra, rb = find(a), find(b)
        if ra == rb:
            ec[ra] += 1
        else:
            parent[rb] = ra
            vc[ra] += vc[rb]
            ec[ra] += ec[rb] + 1
    return all(vc[i] == 0 or ec[i] <= vc[i] for i in range(N))


def alpha(mask):
    best = 0
    sub = mask
    while True:
        if is_pf(sub):
            best = max(best, sub.bit_count())
        if sub == 0:
            break
        sub = (sub - 1) & mask
    return best


def dot(coeff, mask):
    return sum(coeff[i] for i in range(N) if mask >> i & 1)


def main():
    pf_masks = [m for m in range(1 << N) if is_pf(m)]
    for s in range(1 << N):
        lhs = sum(X[i] for i in range(N) if s >> i & 1)
        rhs = alpha(s)
        assert lhs <= rhs, (s, lhs, rhs)
    cut_lhs = sum(Fraction(A[i]) * X[i] for i in range(N))
    cut_rhs = max(dot(A, m) for m in pf_masks)
    assert cut_lhs == Fraction(11, 2)
    assert cut_rhs == 5
    assert cut_lhs > cut_rhs
    assert all(dot(A, m) <= 5 for m in pf_masks)
    assert any(dot(A, m) == 5 for m in pf_masks)
    assert not all(dot(A, m) <= 4 for m in pf_masks)
    out = {
        "graph": EDGES,
        "x": [str(v) for v in X],
        "pf_sets": len(pf_masks),
        "rank_checks": 1 << N,
        "rank_violations": 0,
        "cut": A,
        "cut_lhs": str(cut_lhs),
        "cut_rhs": cut_rhs,
        "cut_violation": str(cut_lhs - cut_rhs),
        "wrong_rhs_4_rejected": True,
    }
    p = ROOT / "decycling_results/finiten/r2472_nonrank_cut_gate.json"
    p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main()
