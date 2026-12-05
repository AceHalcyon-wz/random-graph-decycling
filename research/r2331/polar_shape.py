# -*- coding: utf-8 -*-
"""Is polar(M_0 z, M_1 z) always of the eight-term shape, for ANY two factor
families built from the abstract base aggregates z=(G,a,b,c,w,s)?

If yes, EVERY higher-order deletion-contraction crossing term Xi has the form
    Xi = A G^2 + B G c + L [ab+ac+bc+c^2 - G(w+s)]
and R2331-A(ii) reduces Xi >=_coeff 0 to three finite certificates
    A >= 0, B-L >= 0, L >= 0.
This is the algebraic core of a possible full proof of K.
"""
import json
import os
import random
import sympy as sp

t = sp.symbols('t')
G, a, b, c, w, s = sp.symbols('G a b c w s')
p = sp.symbols('p0 p1 p2')
q = sp.symbols('q0 q1 q2')
r = sp.symbols('r0 r1 r2')


def star(P):
    P0, P1, P2 = P
    return (1+(P0+P1+P2)*t, P0*P1*t**2, P1*P2*t**2, P0*P2*t**2,
            P0*P1*P2*t**3)


def bundle(kind, m):
    return (sp.Integer(1), m*t if kind == 0 else 0, m*t if kind == 1 else 0,
            m*t if kind == 2 else 0, sp.Integer(0))


def add(fam, fac):
    G0, a0, b0, c0, w0, s0 = fam
    g, al, be, ga, ep = fac
    return (sp.expand(G0*g), sp.expand(a0*g+G0*al), sp.expand(b0*g+G0*be),
            sp.expand(c0*g+G0*ga), sp.expand(w0*g+G0*ep),
            sp.expand(g*s0+a0*(be+ga)+b0*(al+ga)+c0*(al+be)))


def XYZ(fam):
    G0, a0, b0, c0, w0, s0 = fam
    return (G0+b0+c0, G0+a0+c0, G0+a0+b0+c0+w0+s0, G0)


def polar(f0, f1):
    X0, Y0, Z0, n0 = XYZ(f0)
    X1, Y1, Z1, n1 = XYZ(f1)
    return sp.expand(X0*Y1+X1*Y0-n0*Z1-n1*Z0)


def fam_from(facs):
    fam = (G, a, b, c, w, s)
    for fac in facs:
        fam = add(fam, fac)
    return fam


KEYS = [(2, 0, 0, 0, 0, 0), (1, 0, 0, 1, 0, 0),
        (1, 0, 0, 0, 1, 0), (1, 0, 0, 0, 0, 1),
        (0, 1, 1, 0, 0, 0), (0, 1, 0, 1, 0, 0),
        (0, 0, 1, 1, 0, 0), (0, 0, 0, 2, 0, 0)]


def one(facs0, facs1):
    P = polar(fam_from(facs0), fam_from(facs1))
    py = sp.Poly(P, G, a, b, c, w, s)
    d = dict(py.terms())
    extra = [k for k in d if k not in KEYS and d[k] != 0]
    L = sp.expand(d.get((0, 1, 1, 0, 0, 0), 0))
    shape = (sp.expand(d.get((1, 0, 0, 0, 1, 0), 0)+L) == 0
             and sp.expand(d.get((1, 0, 0, 0, 0, 1), 0)+L) == 0
             and all(sp.expand(d.get(k, 0)-L) == 0
                     for k in KEYS[5:]))
    A = sp.expand(d.get(KEYS[0], 0))
    B = sp.expand(d.get(KEYS[1], 0))
    pq = list(p)+list(q)+list(r)+[t]

    def neg(expr):
        if expr == 0:
            return 0
        return sum(1 for x in sp.Poly(expr, *pq).coeffs() if int(x) < 0)
    return {'extra_monomials': len(extra), 'shape': shape,
            'A_neg': neg(A), 'B_minus_L_neg': neg(sp.expand(B-L)),
            'L_neg': neg(L)}


def main():
    rng = random.Random(20261113)
    rep = {'sympy': sp.__version__, 'cases': []}
    ok_shape = ok_cert = 0
    for it in range(60):
        def mk():
            fs = []
            for kind in range(3):
                m = rng.randint(0, 2)
                if m:
                    fs.append(bundle(kind, m))
            for _ in range(rng.randint(0, 3)):
                fs.append(star(tuple(rng.randint(0, 3) for _ in range(3))))
            return fs
        f0, f1 = mk(), mk()
        out = one(f0, f1)
        rep['cases'].append(out)
        ok_shape += 1 if out['shape'] and out['extra_monomials'] == 0 else 0
        ok_cert += 1 if all(out[k] == 0 for k in
                            ('A_neg', 'B_minus_L_neg', 'L_neg')) else 0
        print(it, out, flush=True)
    rep['summary'] = {'checked': 60, 'eight_term_shape': ok_shape,
                      'all_three_certificates_nonnegative': ok_cert}
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'polar_shape.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep['summary'], ensure_ascii=False))


if __name__ == '__main__':
    main()
