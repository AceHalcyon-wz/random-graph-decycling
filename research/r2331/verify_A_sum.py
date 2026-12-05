# -*- coding: utf-8 -*-
"""Independent collision test of the key reduction
    [x^alpha] T_c(H_pure; x,t) = sum_{TF sqcup TG = S1} A(S2 u TF, S2 u TG)
between:
  (A) explicit 2^m forest enumeration (pure_star_mtp engine),
  (B) the closed-form A coefficient of the eight-term lemma (A_sum_symbolic).
Concrete integer multiplicities; exact integer t-polynomials on both sides.
"""
import json
import os
import random
import sympy as sp
from pure_star_mtp import build, classes, add, sub, mul
from A_sum_symbolic import coefficient, U_PATH, U_TRI, p, q, r
from base_edge_verify import t as tv


def explicit_coeff(pure, U, alpha):
    edges = build(pure, U, len(pure))
    n, aa, bb, cc, ee = classes(edges, len(U))
    Z = add(n, aa, bb, cc, ee)
    Tc = sub(mul(add(n, bb, cc), add(n, aa, cc)), mul(n, Z))
    code = sum(a*(3**i) for i, a in enumerate(alpha))
    out = {}
    for (te, xm), v in Tc.items():
        if xm == code:
            out[te] = out.get(te, 0)+v
    return sp.Poly(sum(c*tv**te for te, c in out.items()), tv)


def symbolic_coeff(U, alpha, pure):
    # polar(v_F,v_G) is bilinear: summing over beta+gamma=alpha gives
    # 2 * [x^alpha] (Z_A Z_B - n Z), hence the factor 1/2.
    expr = coefficient(alpha, U)/2
    subs = dict(zip(list(p)+list(q)+list(r),
                    sum((list(x) for x in pure), [])))
    return sp.Poly(sp.expand(expr.subs(subs)), tv)


def main():
    rng = random.Random(20261121)
    rep = {'checked': 0, 'match': 0, 'failures': []}
    for name, U in [('path2', U_PATH), ('triangle3', U_TRI)]:
        import itertools
        for alpha in itertools.product(range(3), repeat=len(U)):
            pure = [tuple(rng.randint(0, 2) for _ in range(3))
                    for _ in range(3)]
            A = explicit_coeff(pure, U, alpha)
            B = symbolic_coeff(U, alpha, pure)
            diff = sp.expand(A.as_expr()-B.as_expr())
            rep['checked'] += 1
            if diff == 0:
                rep['match'] += 1
            else:
                rep['failures'].append({'topology': name, 'alpha': alpha,
                                        'pure': pure, 'diff': str(diff)[:160]})
            print(name, alpha, 'OK' if diff == 0 else 'FAIL', flush=True)
    rep['summary'] = {'checked': rep['checked'], 'match': rep['match'],
                      'failures': len(rep['failures'])}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'verify_A_sum.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)
    for x in rep['failures'][:3]:
        print('FAIL', x, flush=True)


if __name__ == '__main__':
    main()
