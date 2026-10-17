# -*- coding: utf-8 -*-
"""R1330: symbolic proof pack for merge-cone quarticity.

(a) For v = E(u, w) (symbolic u in R^15, w > 0), every degree-5..8 monomial
    coefficient of X'(x) vanishes identically: check all 425 monomials via
    the 30x30 integer quadratic forms.
(b) N02 commutes with the star map A(x): basis-vector enumeration (exact).
Saves decycling_results/finiten/r1330_quarticity_proof.json.
"""
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from decycling.paths import out  # noqa: E402
from research.r1293_k4m_transfer import PARTS, st2, merge_blocks, SUBSETS4  # noqa: E402
from research.r1322d_deg5_forms_v2 import build_C  # noqa: E402
import sympy as sp  # noqa: E402


def N02_symvec(usyms):
    out = [sp.Integer(0)] * 15
    for k in range(15):
        pi = PARTS[k]
        if pi[0] == pi[2]:
            continue
        pi2 = merge_blocks(pi, (0, 2))
        out[PARTS.index(pi2)] += usyms[k]
    return out


def N02(u):
    out = [Fraction(0)] * 15
    for k in range(15):
        pi = PARTS[k]
        if pi[0] == pi[2]:
            continue
        pi2 = merge_blocks(pi, (0, 2))
        out[PARTS.index(pi2)] += u[k]
    return out


def star15(u, xs):
    out = [Fraction(0)] * 15
    for k in range(15):
        pi = PARTS[k]
        val = u[k]
        if val == 0:
            continue
        for S in SUBSETS4:
            blocks = [pi[i] for i in S]
            if len(set(blocks)) != len(blocks):
                continue
            pi2 = merge_blocks(pi, S)
            wgt = Fraction(1)
            for i in S:
                wgt *= xs[i]
            out[PARTS.index(pi2)] += val * wgt
    return out


def main():
    usyms = sp.symbols("u0:15", nonnegative=True)
    ws = sp.symbols("wv", positive=True)
    v1 = N02_symvec(list(usyms))
    v = [sp.Integer(0)] * 30
    for k in range(15):
        v[st2(PARTS[k], 0)] = usyms[k]
        v[st2(PARTS[k], 1)] = ws * v1[k]

    tot = 0
    bad = []
    for deg in (5, 6, 7, 8):
        for mono in itertools.product(range(9), repeat=4):
            if sum(mono) != deg:
                continue
            C = build_C(mono)
            expr = 0
            for i in range(30):
                vi = v[i]
                if vi == 0:
                    continue
                for j in range(30):
                    c = C[i][j]
                    if c and v[j] != 0:
                        expr += c * vi * v[j]
            if sp.expand(expr) != 0:
                bad.append(list(mono))
            tot += 1

    xs = [Fraction(2), Fraction(3), Fraction(4), Fraction(5)]
    comm_ok = True
    for k in range(15):
        u = [Fraction(0)] * 15
        u[k] = Fraction(1)
        if star15(N02(u), xs) != N02(star15(u, xs)):
            comm_ok = False

    data = {"monomials_checked": tot, "nonzero": bad,
            "N02_commutes_basis": bool(comm_ok)}
    p = out("finiten", "r1330_quarticity_proof.json")
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(data, fh, ensure_ascii=False, indent=1)
    print(json.dumps(data)[:300])
    print("saved:", p)


if __name__ == "__main__":
    main()
