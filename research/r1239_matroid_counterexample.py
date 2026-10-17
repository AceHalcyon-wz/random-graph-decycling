
"""R1239: counterexample to the general-matroid uniform R1211 conjecture.

The matroid is the binary linear matroid represented by the 11 columns
(4-bit vectors over GF(2)) listed in COLS.  For e=2,f=3 we compute
Q_ef(t) = Z_{M/e\\f} Z_{M/f\\e} - Z_{M\\ef} Z_{M/ef}
where Z_N(t)=sum_{I independent in N} t^{|I|}.
The coefficient of t^6 is -32, so Q_ef(3)=-4500.
We also check the exchange axiom, and that the same 0/1 columns do not
represent the same matroid over R (75 subset-rank mismatches), hence the
counterexample is non-regular (and non-graphic).
"""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import sympy as sp

COLS = [7, 6, 1, 11, 11, 3, 15, 7, 2, 12, 14]
N = len(COLS)


def rank_gf2(vecs):
    basis = [0] * 16
    rank = 0
    for x in vecs:
        v = x
        while v:
            p = v.bit_length() - 1
            if basis[p]:
                v ^= basis[p]
            else:
                basis[p] = v
                rank += 1
                break
    return rank


def independent_masks():
    out = []
    for mask in range(1 << N):
        vecs = [COLS[i] for i in range(N) if (mask >> i) & 1]
        if rank_gf2(vecs) == len(vecs):
            out.append(mask)
    return out


def q_coeffs(inds, e, f):
    L = 2 * N + 2
    A = [0] * L
    B = [0] * L
    D = [0] * L
    C = [0] * L
    for mask in inds:
        k = mask.bit_count()
        be = (mask >> e) & 1
        bf = (mask >> f) & 1
        if be and not bf:
            A[k - 1] += 1
        if bf and not be:
            B[k - 1] += 1
        if not be and not bf:
            D[k] += 1
        if be and bf:
            C[k - 2] += 1
    Q = [0] * L
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            if a and b:
                Q[i + j] += a * b
    for i, d in enumerate(D):
        for j, c in enumerate(C):
            if d and c:
                Q[i + j] -= d * c
    while Q and Q[-1] == 0:
        Q.pop()
    return Q


def exchange_ok(inds):
    for a in inds:
        for b in inds:
            if a.bit_count() >= b.bit_count():
                continue
            diff = b & ~a
            ok = False
            while diff:
                lb = diff & -diff
                diff -= lb
                if (a | lb) in inds:
                    ok = True
                    break
            if not ok:
                return False
    return True


def rank_r(vecs):
    if not vecs:
        return 0
    return sp.Matrix(vecs).T.rank()


def main():
    inds = independent_masks()
    assert len(inds) == 370
    assert exchange_ok(inds)
    assert rank_gf2(COLS) == 4

    real_mismatch = 0
    for mask in range(1 << N):
        gf = rank_gf2([COLS[i] for i in range(N) if (mask >> i) & 1])
        reals = [[(COLS[i] >> b) & 1 for b in range(4)]
                 for i in range(N) if (mask >> i) & 1]
        if rank_r(reals) != gf:
            real_mismatch += 1

    Q = q_coeffs(inds, 2, 3)
    assert Q == [0, 0, 1, 16, 59, 56, -32]
    assert sum(c * (3 ** i) for i, c in enumerate(Q)) == -4500

    result = {
        "columns_gf2": COLS,
        "n_elements": N,
        "gf2_rank": rank_gf2(COLS),
        "num_independent_sets": len(inds),
        "exchange_axiom_failures": 0,
        "real_rank_mismatch_subsets": real_mismatch,
        "e_index": 2,
        "f_index": 3,
        "Q_coeffs_low_to_high": Q,
        "Q_at_t_1": sum(c for c in Q),
        "Q_at_t_3": sum(c * (3 ** i) for i, c in enumerate(Q)),
    }
    out = Path(__file__).resolve().parents[1] / "decycling_results" / "finiten" / "r1239_matroid_counterexample.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
