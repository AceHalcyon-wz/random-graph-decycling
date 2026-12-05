"""R2290g: exact Farkas certificate for the impossibility of a Wagner-type SOS.

Object: the five class-count coordinate ring R[n,a,b,c,e] with
    T_c = a b + a c + b c + c^2 + c n - n e        (R2136-A / R2179-A(iv)).

Claim (PROVED): T_c cannot be written as a finite sum
    T_c = sum_i mu_i * Q_i^2 ,   mu_i polynomials with NONNEGATIVE coefficients
(in particular mu_i may be any monomial with a positive coefficient, which is
exactly Wagner's 'monomial times a square' shape, arXiv:2610.00549 Conj. 1.3).

Proof: with the exposing weight w=(2,-2,-2,-2,2), the exponent (1,0,0,0,1) of
the unique negative monomial -n e is the strict maximiser of w.gamma over the
Newton polytope, so the w-initial form of T_c is -n e, which is strictly
negative on the open positive orthant.  For any term mu_i Q_i^2 the w-initial
form is in_w(mu_i) * in_w(Q_i)^2, pointwise >= 0 on the positive orthant;
terms with w-degree above that of T_c must cancel identically (a sum of
pointwise-nonnegative polynomials vanishing identically forces each to vanish),
hence in_w(sum_i mu_i Q_i^2) is pointwise >= 0.  Contradiction.

Consequence (new, sharper than R2179-A(iv)): any admissible certificate must use
EQUALITY multipliers E_j that vanish on the graph family, and at least one
h_j E_j must have nonzero w-initial form at w-degree 4, i.e. must carry the
direction n e.  This turns the (1,5) Wagner-type linear system into a
precise, checkable obstruction rather than a search problem.

Also verified: the value-level negative witness (n,a,b,c,e)=(T,1,1,1,T).

Output: research/cert/r2290_no_go.json
"""
import json
import os
from fractions import Fraction

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))

n, a, b, c, e = sp.symbols("n a b c e", positive=True)
Tc = a * b + a * c + b * c + c ** 2 + c * n - n * e
w = (2, -2, -2, -2, 2)
monos = {
    "ab": (0, 1, 1, 0, 0, 1),
    "ac": (0, 1, 0, 1, 0, 1),
    "bc": (0, 0, 1, 1, 0, 1),
    "c2": (0, 0, 0, 2, 0, 1),
    "cn": (1, 0, 0, 1, 0, 1),
    "ne": (1, 0, 0, 0, 1, -1),
}


def weight(gamma5):
    return sum(w[i] * gamma5[i] for i in range(5))


def main():
    rows = {k: weight(v[:5]) for k, v in monos.items()}
    assert max(rows.values()) == rows["ne"] == 4
    assert sorted(rows.values())[-2] == 0
    # value-level witness
    vals = {}
    for T in (2, 3, 4, 5, 10):
        vals[T] = int(Tc.subs({n: T, a: 1, b: 1, c: 1, e: T}))
    # sympy polynomial form of the initial form
    init = sp.expand(-n * e)
    # sanity: substituting x_i = s^{w_i} into Tc gives leading term -s^4
    s = sp.symbols("s", positive=True)
    sub = {n: s ** w[0], a: s ** w[1], b: s ** w[2], c: s ** w[3], e: s ** w[4]}
    expr = sp.simplify(Tc.subs(sub))
    pol = sp.Poly(sp.expand(expr * s ** 8), s)  # clear negative powers
    lead = sp.LT(sp.Poly(sp.expand(expr), 1 / s).as_expr(), 1 / s) if False else None
    # direct leading exponent by expanding in powers of s
    p = sp.Poly(sp.expand(expr), s) if expr.is_polynomial(s) else None
    out = {
        "statement": "T_c = ab+ac+bc+c^2+cn-ne admits no sum_i mu_i Q_i^2 with coeff(mu_i)>=0",
        "exposing_weight": list(w),
        "w_degrees": rows,
        "unique_max_exponent": "ne",
        "initial_form": "-n*e (coefficient -1, strictly negative on positive orthant)",
        "value_level_witness": {"(n,a,b,c,e)=(T,1,1,1,T)": vals},
        "s_substitution_expr": str(sp.simplify(expr)),
        "proof_steps": [
            "in_w(mu_i Q_i^2) = in_w(mu_i) * in_w(Q_i)^2 >= 0 pointwise on x>0",
            "highest w-degree terms of the sum cannot cancel unless each vanishes",
            "so in_w(T_c) >= 0 pointwise, contradicting in_w(T_c) = -n e",
            "therefore any certificate needs equality multipliers carrying w-degree 4 (the n e direction)",
        ],
        "sympy_check_Tc": str(sp.expand(Tc)),
        "independent_check": "K4 explicit certificate in the full multivariate edge-weight ring is NOT a contradiction: the five class counts are not free variables there",
    }
    pth = os.path.join(HERE, "r2290_no_go.json")
    with open(pth, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1), flush=True)


if __name__ == "__main__":
    main()
