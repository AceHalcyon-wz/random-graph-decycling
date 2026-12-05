# -*- coding: utf-8 -*-
"""Is T_c(x,t) on pure star graphs SEPARABLE over the non-terminal edges,
i.e. T_c = prod_{e in U} (a_e(t) + b_e(t) x_e + c_e(t) x_e^2) ?
If yes, MTP_star follows from one-edge coefficient positivity and extends to
arbitrary U by induction.  This is a decisive structural test.
"""
import json
import os
import random
from pure_star_mtp import build, classes, add, sub, mul


def tc_dict(edges, ne):
    n, aa, bb, cc, ee = classes(edges, ne)
    Z = add(n, aa, bb, cc, ee)
    return sub(mul(add(n, bb, cc), add(n, aa, cc)), mul(n, Z))


def poly_by_x(Tc, ne):
    out = {}
    for (te, xm), v in Tc.items():
        out.setdefault(xm, {})[te] = out.setdefault(xm, {}).get(te, 0)+v
    return out


def main():
    rng = random.Random(20261120)
    rep = {'sympy': None, 'cases': []}
    for case in range(30):
        n_nt = 3
        pure = [tuple(rng.randint(0, 2) for _ in range(3))
                for _ in range(n_nt)]
        U = [(0, 1), (1, 2)]  # path on 3 non-terminal vertices
        edges = build(pure, U, n_nt)
        Tc = tc_dict(edges, len(U))
        by_x = poly_by_x(Tc, len(U))
        # 3x3 rank-one test on t-polynomial coefficients
        # use t=1 evaluation of each x-coefficient polynomial
        vals = {}
        for xm, d in by_x.items():
            vals[xm] = sum(v for te, v in d.items())
        M = [[vals.get(i + 3*j, 0) for j in range(3)]
             for i in range(3)]
        rank1 = (M[0][0]*M[1][1] == M[0][1]*M[1][0]
                 and M[0][0]*M[1][2] == M[0][2]*M[1][0]
                 and M[0][0]*M[2][1] == M[0][1]*M[2][0]
                 and M[0][0]*M[2][2] == M[0][2]*M[2][0]) \
            if M[0][0] else False
        rep['cases'].append({'pure': pure, 'M': M, 'rank1_at_t1': rank1})
        print('case', case, 'M', M, 'rank1', rank1, flush=True)
    n_rank1 = sum(1 for x in rep['cases'] if x['rank1_at_t1'])
    rep['summary'] = {'cases': len(rep['cases']),
                      'rank1_cases': n_rank1}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'factorize_Tc.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False), flush=True)


if __name__ == '__main__':
    main()
