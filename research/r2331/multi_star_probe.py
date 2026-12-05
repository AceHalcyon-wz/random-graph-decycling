# -*- coding: utf-8 -*-
"""R2331 probe: extend the eight-term certificate to a k-star polarisation.

Object: P_k(mu_1,...,mu_k;F) = polar(v(F + star(mu_1)+...+star(mu_k)),
                                      v(F + star(mu_1+...+mu_k)))
      = X_0Y_1 + X_1Y_0 - n_0Z_1 - n_1Z_0.
k=2 is exactly C_h (R2331-A, PROVED candidate).  k=3 is the first term of
D_{h,g} when the two non-terminal edges share a vertex.

We check: (a) coefficient signs on the abstract six-aggregate cone;
          (b) coefficient signs for explicit F (random bundles + stars);
          (c) whether the k=2 lower-bound identity generalises.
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
            sp.expand(g*s0 + a0*(be+ga)+b0*(al+ga)+c0*(al+be)))


def XYZ(fam):
    G0, a0, b0, c0, w0, s0 = fam
    return (G0+b0+c0, G0+a0+c0, G0+a0+b0+c0+w0+s0, G0)


def polar(f0, f1):
    X0, Y0, Z0, n0 = XYZ(f0)
    X1, Y1, Z1, n1 = XYZ(f1)
    return sp.expand(X0*Y1+X1*Y0-n0*Z1-n1*Z0)


def build(facs):
    fam = (sp.Integer(1),) + (sp.Integer(0),)*5
    for fac in facs:
        fam = add(fam, fac)
    return fam


def eps_P2(facs):
    gs = [f[0] for f in facs]
    return sp.expand(sum(f[4]*sp.prod([g for j, g in enumerate(gs) if j != i])**2
                         for i, f in enumerate(facs)))


def sign_profile(expr, syms):
    py = sp.Poly(expr, *syms)
    vals = [int(x) for x in py.coeffs()]
    return {'n_terms': len(vals), 'min': min(vals), 'max': max(vals),
            'n_neg': sum(1 for x in vals if x < 0)}


def main():
    rng = random.Random(20261108)
    rep = {'sympy': sp.__version__}
    allsyms = list(p)+list(q)+list(r)+[G, a, b, c, w, s, t]
    k2 = polar(build([star(p), star(q)]),
               build([star(tuple(p[i]+q[i] for i in range(3)))]))
    k3 = polar(build([star(p), star(q), star(r)]),
               build([star(tuple(p[i]+q[i]+r[i] for i in range(3)))]))
    rep['k2_abstract'] = sign_profile(sp.expand(k2), allsyms)
    rep['k3_abstract'] = sign_profile(sp.expand(k3), allsyms)
    print('k2', rep['k2_abstract'], flush=True)
    print('k3', rep['k3_abstract'], flush=True)

    # explicit F: random bundles + stars
    neg3 = []
    total = 0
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
        mu, nu, ro = star(pv), star(qv), star(rv)
        la = star(tuple(pv[i]+qv[i]+rv[i] for i in range(3)))
        f0 = build(facs+[mu, nu, ro])
        f1 = build(facs+[la])
        val = sp.Poly(sp.expand(polar(f0, f1)), t)
        total += 1
        if min(int(x) for x in val.all_coeffs()) < 0:
            neg3.append({'p': pv, 'q': qv, 'r': rv,
                         'coeffs': [int(x) for x in val.all_coeffs()]})
            if len(neg3) >= 3:
                break
    rep['k3_explicit'] = {'checked': total, 'negative_cases': len(neg3),
                          'examples': neg3}
    print('k3 explicit', rep['k3_explicit'], flush=True)

    # Is polar(v(K1),v(K2)) >= 0 for two INDEPENDENT base factor families?
    neg_ind = 0
    for it in range(300):
        f1 = []
        f2 = []
        for _ in range(rng.randint(0, 3)):
            f1.append(star(tuple(rng.randint(0, 2) for _ in range(3))))
        for _ in range(rng.randint(0, 3)):
            f2.append(star(tuple(rng.randint(0, 2) for _ in range(3))))
        val = sp.Poly(sp.expand(polar(build(f1), build(f2))), t)
        if min(int(x) for x in val.all_coeffs()) < 0:
            neg_ind += 1
    rep['independent_families'] = {'checked': 300, 'negative_cases': neg_ind}
    print('independent', rep['independent_families'], flush=True)

    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      'multi_star_probe.json')
    with open(fn, 'w', encoding='utf-8') as f:
        json.dump(rep, f, ensure_ascii=False, indent=1)
    print(json.dumps(rep, ensure_ascii=False, indent=1)[:2000])


if __name__ == '__main__':
    main()
