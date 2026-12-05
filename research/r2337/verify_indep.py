# -*- coding: utf-8 -*-
"""R2337 independent-engine verification of the symbolic coefficients:
brute-force enumeration of the pure-star multigraph's forests (pure_star_mtp
engine) vs the symbolic A-sum polynomial, specialised at random integer
multiplicities. Compares [x^alpha] T_c as a polynomial in t."""
import json, os, random, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'r2331'))
import pure_star_mtp as PS

tv = sp.symbols('t')


def bf_coeff(pure, nt_edges, alpha):
    n_nt = len(pure)
    ne = len(nt_edges)
    edges = PS.build(pure, nt_edges, n_nt)
    n, a, b, c, e = PS.classes(edges, ne)
    Z = PS.add(n, a, b, c, e)
    ZA = PS.add(n, b, c)
    ZB = PS.add(n, a, c)
    Tc = PS.sub(PS.mul(ZA, ZB), PS.mul(n, Z))
    xm = sum(3 ** i for i, al in enumerate(alpha) if al >= 1)
    poly = sp.Integer(0)
    for (te, xmv), val in Tc.items():
        if xmv == xm:
            poly += int(val) * tv ** te
    return sp.expand(poly)


def check(case, poly_str, n, U, alpha, rng, trials=8):
    ms = sp.symbols(' '.join('m%d_%d' % (v, i) for v in range(n)
                             for i in range(3)))
    P = sp.sympify(poly_str)
    bad = 0
    for tr in range(trials):
        vals = [rng.randint(0, 3) for _ in range(3 * n)]
        pure = [tuple(vals[3 * v:3 * v + 3]) for v in range(n)]
        lhs = sp.expand(P.subs(dict(zip(ms, vals))))
        rhs = bf_coeff(pure, U, alpha)
        if sp.expand(lhs - 2*rhs) != 0:
            bad += 1
            print('MISMATCH', case, pure, sp.expand(lhs-2*rhs), flush=True)
    print(case, 'trials', trials, 'mismatches', bad, flush=True)
    return bad


def main():
    rng = random.Random(20261117)
    out = {}
    d1 = json.load(open(os.path.join(HERE, 'indep_mults.json'), encoding='utf-8'))
    out['path2'] = check('path2_alpha11', d1['path2_alpha11']['poly'],
                         3, [(0, 1), (1, 2)], (1, 1), rng)
    d2p = os.path.join(HERE, 'indep_mults2.json')
    if os.path.exists(d2p):
        d2 = json.load(open(d2p, encoding='utf-8'))
        if 'triangle_alpha111' in d2 and 'poly' in d2['triangle_alpha111']:
            out['triangle'] = check('triangle_alpha111',
                                    d2['triangle_alpha111']['poly'],
                                    3, [(0, 1), (1, 2), (0, 2)], (1, 1, 1),
                                    rng)
    with open(os.path.join(HERE, 'verify_indep.json'), 'w',
              encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
