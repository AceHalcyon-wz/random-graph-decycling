# -*- coding: utf-8 -*-
"""R2331: explicit factor formula and coefficient anatomy of the mixed term
D_{h,g} of R2329-A(i), for the minimal H with three non-terminal stars
x,y,z (multiplicities mu,nu,rho) and two non-terminal edges h=xy, g=yz.

D = polar(v(H-h-g), v((H/g)/h)) + polar(v((H/g)-h), v((H-g)/h))
  = polar(v(F+mu+nu+rho), v(F+(mu+nu+rho)))
  + polar(v(F+mu+(nu+rho)), v(F+(mu+nu)+rho)).

Checks: (a) aggregate-level expansion sign profile;
        (b) 600 explicit-F adversarial cases;
        (c) whether the two summands are separately nonnegative (no-go).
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


def build(facs):
    # start from the ABSTRACT common base factor family, not the empty one:
    # only then is the certificate valid for every F.
    fam = (G, a, b, c, w, s)
    for fac in facs:
        fam = add(fam, fac)
    return fam


def addv(P, Q):
    return tuple(P[i]+Q[i] for i in range(3))


def D_expr():
    mu, nu, ro = star(p), star(q), star(r)
    F = (G, a, b, c, w, s)
    K1 = build([mu, nu, ro])
    K2 = build([star(addv(addv(p, q), r))])
    L1 = build([mu, star(addv(q, r))])
    L2 = build([star(addv(p, q)), ro])
    return sp.expand(polar(K1, K2)+polar(L1, L2)), polar(K1, K2), polar(L1, L2)


D, D1, D2 = D_expr()
allsyms = list(p)+list(q)+list(r)+[G, a, b, c, w, s, t]


def prof(expr, syms):
    py = sp.Poly(expr, *syms)
    vals = [int(x) for x in py.coeffs()]
    return {'n_terms': len(vals), 'min': min(vals), 'max': max(vals),
            'n_neg': sum(1 for x in vals if x < 0)}


def main():
    rng = random.Random(20261109)
    rep = {'sympy': sp.__version__,
           'D_aggregate': prof(D, allsyms),
           'D1_aggregate': prof(D1, allsyms),
           'D2_aggregate': prof(D2, allsyms)}
    print('aggregate', rep['D_aggregate'], rep['D1_aggregate'],
          rep['D2_aggregate'], flush=True)

    # fast evaluator: substitute p,q,r first, then the six aggregates
    Dp = sp.Poly(D, G, a, b, c, w, s)
    D1p = sp.Poly(D1, G, a, b, c, w, s)
    terms = [(m, sp.expand(co)) for m, co in Dp.terms() if co != 0]
    terms1 = [(m, sp.expand(co)) for m, co in D1p.terms() if co != 0]

    def evaluate(terms_, pv, qv, rv, fam):
        sub = dict(zip(list(p)+list(q)+list(r), list(pv)+list(qv)+list(rv)))
        vals = fam
        out = sp.Integer(0)
        for mon, coeff in terms_:
            cp = sp.expand(coeff.subs(sub))
            if cp == 0:
                continue
            term = cp
            for v, e in zip(vals, mon):
                if e:
                    term *= v**e
            out += term
        return sp.Poly(sp.expand(out), t)

    negD, negD1, negD2, total = [], [], [], 0
    for it in range(600):
        facs = []
        for kind in range(3):
            m = rng.randint(0, 2)
            if m:
                facs.append(bundle(kind, m))
        for _ in range(rng.randint(0, 2)):
            facs.append(star(tuple(rng.randint(0, 2) for _ in range(3))))
        pv = tuple(rng.randint(0, 3) for _ in range(3))
        qv = tuple(rng.randint(0, 3) for _ in range(3))
        rv = tuple(rng.randint(0, 3) for _ in range(3))
        fam = build(facs)
        d = evaluate(terms, pv, qv, rv, fam)
        d1 = evaluate(terms1, pv, qv, rv, fam)
        d2 = sp.Poly(sp.expand(d.as_expr()-d1.as_expr()), t)
        total += 1
        if min(int(x) for x in d.all_coeffs()) < 0:
            negD.append({'p': pv, 'q': qv, 'r': rv,
                         'coeffs': [int(x) for x in d.all_coeffs()]})
        if min(int(x) for x in d1.all_coeffs()) < 0:
            negD1.append(1)
        if min(int(x) for x in d2.all_coeffs()) < 0:
            negD2.append(1)
    rep['explicit'] = {'checked': total, 'D_negative': len(negD),
                       'D1_negative': len(negD1), 'D2_negative': len(negD2),
                       'D_negative_examples': negD[:3]}
    print('explicit', {k: v for k, v in rep['explicit'].items()
                       if k != 'D_negative_examples'}, flush=True)
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'D_hg_probe.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)


if __name__ == '__main__':
    main()
